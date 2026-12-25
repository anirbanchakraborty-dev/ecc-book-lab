// survivor_traceback4.sv
//
// From "Lab: Viterbi Design Space" in Error Correction Coding.
// Synthesizable, with one clock and a synchronous reset.
//
// The survivor memory of survivor_traceback with two ticks for each clock with enable high. DEPTH still
// counts ticks, and it is even and at least 4. A bank holds DEPTH/2 words, and a word holds the two bits
// of each state that path_metrics4_block gives for the two ticks of a clock. The trace and the decoder
// therefore go back two ticks with each word that they read. The order of the banks, the directions and
// the buffer are those of survivor_traceback. The bits of a clock come out 2 DEPTH + 1 clocks with
// enable after its decisions came in, message_a for the first tick and message_b for the second, and
// ready marks these clocks.

module survivor_traceback4 #(
    parameter int M     = 6,
    parameter int DEPTH = 64
) (
    input  logic                 clk,
    input  logic                 reset,
    input  logic                 enable,
    input  logic [2**M-1:0][1:0] dropped,
    input  logic [M-1:0]         start,
    output logic                 ready,
    output logic                 message_a,
    output logic                 message_b
);

  localparam int HALF = DEPTH / 2;
  localparam int A = $clog2(HALF);
  localparam logic [A-1:0] LAST = A'(HALF - 1);

  // the place in the block, and the bank and the direction in which the block is written
  logic [A-1:0] place, forward, back;
  logic [1:0]   bank, traced;
  logic         down, traced_down, last;
  logic [2:0]   blocks;

  assign last        = place == LAST;
  assign forward     = down ? LAST - place : place;
  assign traced      = bank == 2'd0 ? 2'd2 : bank - 2'd1;
  assign traced_down = bank == 2'd0 ? ~down : down;
  assign back        = traced_down ? place : LAST - place;

  always_ff @(posedge clk)
    if (reset) begin
      place  <= '0;
      bank   <= '0;
      down   <= 1'b0;
      blocks <= '0;
    end else if (enable) begin
      place <= last ? '0 : place + 1'b1;
      if (last) begin
        bank <= bank == 2'd2 ? 2'd0 : bank + 2'd1;
        if (bank == 2'd2) down <= ~down;
        if (blocks != 3'd4) blocks <= blocks + 1'b1;
      end
    end

  logic [2:0][2**M-1:0][1:0] q;
  for (genvar b = 0; b < 3; b++) begin : g_bank
    decision_bank #(.WIDTH(2 * 2 ** M), .WORDS(HALF)) u_bank (
        .clk, .enable, .write(bank == 2'(b)), .address(bank == 2'(b) ? forward : back), .d(dropped),
        .q(q[b]));
  end

  // one clock later the two words have been read
  logic         first, full, turned;
  logic [1:0]   decode_from, trace_from;
  logic [A-1:0] spot;
  logic [M-1:0] held, trace, trace_now, decode, decode_now;

  assign trace_now  = first ? held : trace;
  assign decode_now = first ? trace : decode;

  // the state two ticks earlier is (4s + 2x + y) mod 2^M
  always_ff @(posedge clk)
    if (enable) begin
      first       <= place == '0;
      decode_from <= bank;
      trace_from  <= traced;
      if (last) held <= start;
      trace  <= M'({trace_now, q[trace_from][trace_now]});
      decode <= M'({decode_now, q[decode_from][decode_now]});
    end

  // the buffer that puts the pairs of bits of a block back in order
  logic [HALF-1:0][1:0] turn;
  always_ff @(posedge clk) begin
    ready <= enable & full & ~reset;
    if (reset) begin
      full   <= 1'b0;
      turned <= 1'b0;
    end else if (enable) begin
      full <= blocks == 3'd4;
      if (last) turned <= ~turned;
    end
    if (enable) begin
      spot                   <= turned ? LAST - place : place;
      {message_a, message_b} <= turn[spot];
      turn[spot]             <= {decode_now[M-2], decode_now[M-1]};
    end
  end

endmodule
