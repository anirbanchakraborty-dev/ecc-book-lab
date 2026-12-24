// survivor_exchange.sv
//
// From "Survivor Memory and High-Speed Viterbi" in Error Correction Coding.
// Synthesizable, with one clock and a synchronous reset.
//
// Survivor memory by register exchange, one tick for each clock with enable high. dropped[s] is the
// bit that the survivor of state s drops at this tick, in the order of path_metrics2. After tick t,
// history[s][i] holds the message bit of tick t - i on the survivor of state s. The places i < M need no
// flip-flop, since they are the bits of s itself. The message bit of tick t - DEPTH leaves on message,
// taken from the survivor of the state named by start at tick t. ready marks the clocks after which
// message holds such a bit, from the tick number DEPTH + 1 after a reset on. DEPTH is at least M + 1.

module survivor_exchange #(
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

  localparam int STATES = 2 ** M;
  localparam int C      = $clog2(DEPTH + 1);

  logic [STATES-1:0][DEPTH-1:M] history;
  logic [C-1:0]                 ticks;
  logic                         full;
  logic [M-1:0]                 source;

  assign full   = ticks == C'(DEPTH);
  assign source = {start[M-2:0], dropped[start]};

  for (genvar s = 0; s < STATES; s++) begin : g_state
    localparam int P0 = (2 * s) % STATES;
    localparam int P1 = P0 + 1;
    always_ff @(posedge clk)
      if (enable) begin
        history[s][M] <= dropped[s];
        for (int i = M + 1; i < DEPTH; i++)
          history[s][i] <= dropped[s] ? history[P1][i-1] : history[P0][i-1];
      end
  end

  always_ff @(posedge clk) begin
    ready <= enable & full & ~reset;
    if (enable) message <= history[source][DEPTH-1];
    if (reset) ticks <= '0;
    else if (enable & ~full) ticks <= ticks + 1'b1;
  end

endmodule
