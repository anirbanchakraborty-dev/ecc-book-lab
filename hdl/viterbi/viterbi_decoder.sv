// viterbi_decoder.sv
//
// From "Project: A Viterbi Decoder" in Error Correction Coding.
// Synthesizable, with one clock and a synchronous reset.
//
// A soft decision Viterbi decoder for a rate 1/2 feedforward code with memory M and generators G1 and
// G2. A clock with valid high brings one pair of values, and last marks the last pair of a block. The
// first pair after a reset or after a last pair starts a block. A block starts and ends in the zero
// state, so its last M message bits are zeros. It has more than M pairs and no upper limit. A block may
// follow another one without a gap, and a clock without valid inside a block only waits.
//
// out_valid marks one clock for each pair, in the order of the pairs, with the message bit in message
// and with out_last at the last pair of its block. The bit of a tick appears when the survivor memory
// takes the tick 4 DEPTH + 1 places later. Between two blocks an idle clock feeds the survivor memory
// one tick of padding, a word of zeros, until every bit has left.

module viterbi_decoder #(
    parameter int M     = 6,
    parameter int G1    = 'o171,
    parameter int G2    = 'o133,
    parameter int Q     = 4,
    parameter int W     = 8,
    parameter int DEPTH = 64
) (
    input  logic                clk,
    input  logic                reset,
    input  logic                valid,
    input  logic                last,
    input  logic signed [Q-1:0] y1,
    input  logic signed [Q-1:0] y2,
    output logic                out_valid,
    output logic                out_last,
    output logic                message
);

  localparam int DELAY = 4 * DEPTH + 1;
  localparam int PLACES = 4 * DEPTH;
  localparam int C = $clog2(M + 1);
  localparam int O = $clog2(DELAY + 1);
  localparam int A = $clog2(PLACES);

  // age counts the pairs of the open block up to M, and 0 means that no block is open.
  // owed counts the ticks that must still follow before the last bit has left.
  logic [C-1:0] age;
  logic [O-1:0] owed;
  logic         known, pad;

  assign known = age != C'(M);
  assign pad   = ~valid & age == '0 & owed != '0;

  always_ff @(posedge clk)
    if (reset) begin
      age  <= '0;
      owed <= '0;
    end else if (valid) begin
      age <= last ? '0 : known ? age + 1'b1 : age;
      if (last) owed <= O'(DELAY);
    end else if (pad) owed <= owed - 1'b1;

  // the decisions of a pair come out of the array two clock edges after it, and so do its marks
  logic            real_tick;
  logic [2**M-1:0] dropped;
  logic            pad_1, pad_2, last_1, last_2;

  path_metrics_block #(.M(M), .G1(G1), .G2(G2), .Q(Q), .W(W)) u_array (
      .clk, .reset, .enable(valid), .known, .y1, .y2, .ready(real_tick), .dropped);

  always_ff @(posedge clk) begin
    pad_1  <= pad & ~reset;
    pad_2  <= pad_1 & ~reset;
    last_1 <= last;
    last_2 <= last_1;
  end

  // the survivor memory, in which a word of zeros keeps the trace in state 0
  logic            tick, turned_out;
  logic [2**M-1:0] word;

  assign tick = real_tick | pad_2;
  assign word = pad_2 ? '0 : dropped;

  survivor_traceback #(.M(M), .DEPTH(DEPTH)) u_survivors (
      .clk, .reset, .enable(tick), .dropped(word), .start('0), .ready(turned_out), .message);

  // the marks of a tick wait 4 DEPTH ticks in a memory and one in a register
  logic [A-1:0] mark_place;
  logic [1:0]   mark_q, mark;

  decision_bank #(.WIDTH(2), .WORDS(PLACES)) u_marks (
      .clk, .enable(tick), .write(1'b1), .address(mark_place), .d({real_tick, last_2}), .q(mark_q));

  always_ff @(posedge clk) begin
    if (reset) mark_place <= '0;
    else if (tick) mark_place <= mark_place == A'(PLACES - 1) ? '0 : mark_place + 1'b1;
    if (tick) mark <= mark_q;
  end

  assign out_valid = turned_out & mark[1];
  assign out_last  = turned_out & mark[1] & mark[0];

endmodule
