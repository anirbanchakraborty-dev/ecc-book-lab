// viterbi_decoder4.sv
//
// From "Lab: Viterbi Design Space" in Error Correction Coding.
// Synthesizable, with one clock and a synchronous reset.
//
// The decoder viterbi_decoder with two ticks for each clock. A clock with valid high brings the pairs of
// two ticks, y1a and y2a for the first and y1b and y2b for the second, and last marks the clock with the
// last two pairs of a block. A block has an even number of pairs, more than M, and M is even. It starts
// and ends in the zero state, so its last M message bits are zeros. Blocks may follow without a gap,
// and a clock without valid inside a block only waits.
//
// out_valid marks one clock for each clock that brought pairs, in the same order, with the message bits
// of its two ticks in message_a and message_b and with out_last at the end of a block. The bits appear
// when the survivor memory takes the clock 2 DEPTH + 1 places later. DEPTH counts ticks and is even.
// Between two blocks an idle clock feeds the survivor memory a word of zeros, which is two ticks of
// padding, until every bit has left. PARALLEL chooses the form of acs4.

module viterbi_decoder4 #(
    parameter int M     = 6,
    parameter int G1    = 'o171,
    parameter int G2    = 'o133,
    parameter int Q     = 4,
    parameter int W     = 8,
    parameter int DEPTH = 64,
    parameter int PARALLEL = 1
) (
    input  logic                clk,
    input  logic                reset,
    input  logic                valid,
    input  logic                last,
    input  logic signed [Q-1:0] y1a,
    input  logic signed [Q-1:0] y2a,
    input  logic signed [Q-1:0] y1b,
    input  logic signed [Q-1:0] y2b,
    output logic                out_valid,
    output logic                out_last,
    output logic                message_a,
    output logic                message_b
);

  localparam int PLACES = 2 * DEPTH;
  localparam int DELAY = PLACES + 1;
  localparam int C = $clog2(M / 2 + 1);
  localparam int O = $clog2(DELAY + 1);
  localparam int A = $clog2(PLACES);

  // age counts the clocks of the open block up to M/2, and 0 means that no block is open.
  // owed counts the words that must still follow before the last bits have left.
  logic [C-1:0] age;
  logic [O-1:0] owed;
  logic         known, pad;

  assign known = age != C'(M / 2);
  assign pad   = ~valid & age == '0 & owed != '0;

  always_ff @(posedge clk)
    if (reset) begin
      age  <= '0;
      owed <= '0;
    end else if (valid) begin
      age <= last ? '0 : known ? age + 1'b1 : age;
      if (last) owed <= O'(DELAY);
    end else if (pad) owed <= owed - 1'b1;

  // the decisions of a clock come out of the array two clock edges after it, and so do its marks
  logic                 real_word;
  logic [2**M-1:0][1:0] dropped;
  logic                 pad_1, pad_2, last_1, last_2;

  path_metrics4_block #(.M(M), .G1(G1), .G2(G2), .Q(Q), .W(W), .PARALLEL(PARALLEL)) u_array (
      .clk, .reset, .enable(valid), .known, .y1a, .y2a, .y1b, .y2b, .ready(real_word), .dropped);

  always_ff @(posedge clk) begin
    pad_1  <= pad & ~reset;
    pad_2  <= pad_1 & ~reset;
    last_1 <= last;
    last_2 <= last_1;
  end

  // the survivor memory, in which a word of zeros keeps the trace in state 0
  logic                 take, turned_out;
  logic [2**M-1:0][1:0] word;

  assign take = real_word | pad_2;
  assign word = pad_2 ? '0 : dropped;

  survivor_traceback4 #(.M(M), .DEPTH(DEPTH)) u_survivors (
      .clk, .reset, .enable(take), .dropped(word), .start('0), .ready(turned_out), .message_a, .message_b);

  // the marks of a word wait 2 DEPTH places in a memory and one in a register
  logic [A-1:0] mark_place;
  logic [1:0]   mark_q, mark;

  decision_bank #(.WIDTH(2), .WORDS(PLACES)) u_marks (
      .clk, .enable(take), .write(1'b1), .address(mark_place), .d({real_word, last_2}), .q(mark_q));

  always_ff @(posedge clk) begin
    if (reset) mark_place <= '0;
    else if (take) mark_place <= mark_place == A'(PLACES - 1) ? '0 : mark_place + 1'b1;
    if (take) mark <= mark_q;
  end

  assign out_valid = turned_out & mark[1];
  assign out_last  = turned_out & mark[1] & mark[0];

endmodule
