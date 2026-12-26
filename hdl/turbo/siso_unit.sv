// siso_unit.sv
//
// From "Project: A Max-Log-MAP SISO Decoder" in Error Correction Coding.
// Synthesizable, with one clock and a synchronous reset.
//
// A max-log-MAP decoder of the eight-state LTE code that works through windows of WINDOW places. A
// block starts and ends in state 0, so its three tail places are fed in like all others and last
// marks the third. The forward metrics follow the input, the backward metrics run over the window
// before it, and the values of a window leave in reverse order, each with the tag of its place. A
// block with fresh low starts the backward metrics at the values which the latest block with the same
// half left behind, and a block with fresh high starts them at 0. The unit takes a place on a clock
// with valid and ready both high.

module siso_unit #(
    parameter int V       = 8,
    parameter int Q       = 6,
    parameter int T       = 13,
    parameter int W       = 11,
    parameter int START   = 344,
    parameter int WINDOW  = 32,
    parameter int WINDOWS = 192
) (
    input  logic                clk,
    input  logic                reset,
    input  logic                valid,
    output logic                ready,
    input  logic                last,
    input  logic                fresh,
    input  logic                half,
    input  logic signed [V-1:0] v,
    input  logic signed [Q-1:0] q,
    input  logic        [T-1:0] tag,
    output logic                out_valid,
    output logic                out_last,
    output logic signed [V-1:0] out_e,
    output logic                out_bit,
    output logic        [T-1:0] out_tag
);

  localparam int I = $clog2(WINDOW);
  localparam int J = $clog2(WINDOWS + 1);
  localparam int K = $clog2(2 * WINDOWS);
  typedef logic [7:0][W-1:0] metrics_t;
  localparam metrics_t KNOWN = {{7{W'(-START)}}, W'(0)};

  // what the backward recursion must know about a window
  typedef struct packed {
    logic [I-1:0] top;     // the number of its last place
    logic         flip;    // whether its places lie in reverse order
    logic         last;    // whether the block ends with it
    logic         fresh;
    logic         half;
    logic [J-1:0] number;  // its number in the block
  } window_t;

  // the forward recursion, which follows the input
  logic         open, flip, fresh_q, half_q, accept, ends;
  logic [I-1:0] place;
  logic [J-1:0] number;
  metrics_t     alpha, alpha_q, alpha_next;
  window_t      made;

  assign accept = valid & ready;
  assign ends   = accept & (last | place == I'(WINDOW - 1));
  assign alpha  = open ? alpha_q : KNOWN;
  assign made   = {place, flip, last, open ? fresh_q : fresh, open ? half_q : half, number};

  metric_step #(.V(V), .Q(Q), .W(W), .BACKWARD(1'b0)) u_forward (
      .v, .q, .from(alpha), .to(alpha_next));

  always_ff @(posedge clk) begin
    if (accept) begin
      alpha_q <= alpha_next;
      fresh_q <= made.fresh;
      half_q  <= made.half;
      flip    <= flip ^ ends;
    end
    if (reset) begin
      open   <= 1'b0;
      place  <= '0;
      number <= '0;
    end else if (accept) begin
      open   <= ~last;
      place  <= ends ? '0 : place + 1'b1;
      number <= last ? '0 : number + J'(ends);
    end
  end

  // the hand-over: a finished window waits while the one before it is still being read
  logic         busy, waiting, load;
  logic [I-1:0] count;
  window_t      held, now;

  assign load  = (ends | waiting) & (~busy | count == '0);
  assign ready = ~waiting;

  always_ff @(posedge clk) begin
    if (ends) held <= made;
    if (load) now <= waiting ? held : made;
    count <= load ? (waiting ? held.top : made.top) : count - 1'b1;
    if (reset) begin
      busy    <= 1'b0;
      waiting <= 1'b0;
    end else begin
      busy    <= load | (busy & count != '0);
      waiting <= (ends | waiting) & ~load;
    end
  end

  // one bank for the places of a window, written and read in the same clock
  metrics_t            alpha_1;
  logic signed [V-1:0] v_1;
  logic signed [Q-1:0] q_1;
  logic [T-1:0]        tag_1;

  two_port_bank #(.WIDTH(8 * W + V + Q + T), .WORDS(WINDOW)) u_window (
      .clk, .write(accept), .write_address(place ^ {I{flip}}), .d({alpha, v, q, tag}),
      .read_address(count ^ {I{now.flip}}), .q({alpha_1, v_1, q_1, tag_1}));

  // the backward recursion, one clock behind the reading
  logic     valid_1, first_1, end_1, last_1, fresh_1, same_1, keep;
  logic [K-1:0] keep_address, start_address;
  metrics_t beta, beta_q, beta_next, kept;

  assign start_address = {now.number[K-2:0], now.half};
  assign beta = ~first_1 ? beta_q : last_1 ? KNOWN : fresh_1 ? '0 : same_1 ? beta_q : kept;

  metric_step #(.V(V), .Q(Q), .W(W), .BACKWARD(1'b1)) u_backward (
      .v(v_1), .q(q_1), .from(beta), .to(beta_next));

  // the metrics in front of a window are the start of the window before it in the next iteration
  two_port_bank #(.WIDTH(8 * W), .WORDS(2 * WINDOWS)) u_kept (
      .clk, .write(keep), .write_address(keep_address), .d(beta_next),
      .read_address(start_address), .q(kept));

  always_ff @(posedge clk) begin
    first_1      <= count == now.top;
    end_1        <= count == '0;
    last_1       <= now.last;
    fresh_1      <= now.fresh;
    keep_address <= {now.number[K-2:0] - 1'b1, now.half};
    keep         <= busy & count == '0 & now.number != '0;
    same_1       <= keep & keep_address == start_address;
    valid_1      <= busy & ~reset;
    if (valid_1) beta_q <= beta_next;
  end

  // the extrinsic value, four clocks behind the backward recursion
  extrinsic_value #(.V(V), .Q(Q), .W(W)) u_extrinsic (
      .clk, .v(v_1), .q(q_1), .alpha(alpha_1), .beta, .e(out_e), .bit_out(out_bit));

  logic [2:0]        valid_q, last_q;
  logic [2:0][T-1:0] tag_q;
  always_ff @(posedge clk) begin
    {out_valid, valid_q} <= reset ? '0 : {valid_q, valid_1};
    {out_last, last_q}   <= {last_q, last_1 & end_1};
    {out_tag, tag_q}     <= {tag_q, tag_1};
  end

endmodule
