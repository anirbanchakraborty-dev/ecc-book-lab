// survivor_traceback.sv
//
// From "Survivor Memory and High-Speed Viterbi" in Error Correction Coding.
// Synthesizable, with one clock and a synchronous reset.
//
// Survivor memory by traceback in three banks, one tick for each clock with enable high. The ticks
// after a reset are cut into blocks of DEPTH ticks. While block k is written into bank k mod 3, the
// decisions of block k - 1 are read last tick first by the trace, which starts from the state named by
// start at the last tick of block k - 1. In the same clocks block k - 3 is read last tick first by the
// decoder, from the bank and the address that block k is about to overwrite. It starts at the state
// where the trace of the block before ended. The message bits of a block appear last tick first, and a
// buffer of DEPTH bits turns them around. dropped has the order of path_metrics2. message holds the bit
// of a tick 4 DEPTH + 1 ticks after its decisions came in, and ready marks these clocks. DEPTH is at least 2.

module survivor_traceback #(
    parameter int M     = 6,
    parameter int DEPTH = 64
) (
    input  logic            clk,
    input  logic            reset,
    input  logic            enable,
    input  logic [2**M-1:0] dropped,
    input  logic [M-1:0]    start,
    output logic            ready,
    output logic            message
);

  localparam int A = $clog2(DEPTH);
  localparam logic [A-1:0] LAST = A'(DEPTH - 1);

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

  logic [2:0][2**M-1:0] q;
  for (genvar b = 0; b < 3; b++) begin : g_bank
    decision_bank #(.WIDTH(2 ** M), .WORDS(DEPTH)) u_bank (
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

  always_ff @(posedge clk)
    if (enable) begin
      first       <= place == '0;
      decode_from <= bank;
      trace_from  <= traced;
      if (last) held <= start;
      trace  <= {trace_now[M-2:0], q[trace_from][trace_now]};
      decode <= {decode_now[M-2:0], q[decode_from][decode_now]};
    end

  // the buffer that puts the bits of a block back in order
  logic [DEPTH-1:0] turn;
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
      spot       <= turned ? LAST - place : place;
      message    <= turn[spot];
      turn[spot] <= decode_now[M-1];
    end
  end

endmodule
