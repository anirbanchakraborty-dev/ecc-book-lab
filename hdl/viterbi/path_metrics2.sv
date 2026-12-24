// path_metrics2.sv
//
// From "Viterbi Decoder Architecture" in Error Correction Coding.
// Synthesizable, with one clock and a synchronous reset.
//
// The path metrics of a rate 1/2 feedforward code with memory M and generators G1 and G2, one tick for
// each clock with enable high. A state is the last M message bits, newest first, and the oldest
// bit stands at tap M of a generator. The branch metrics are registered, so a pair of values reaches
// the path metrics and the decisions at the second clock edge. Reset sets every path metric to 0,
// which is the start for an unknown encoder state. dropped[s] is the bit that the survivor of state s
// drops, and ready marks the clocks after which metrics and dropped hold a new tick.

module path_metrics2 #(
    parameter int M  = 6,
    parameter int G1 = 'o171,
    parameter int G2 = 'o133,
    parameter int Q  = 3,
    parameter int W  = 6
) (
    input  logic                       clk,
    input  logic                       reset,
    input  logic                       enable,
    input  logic signed [Q-1:0]        y1,
    input  logic signed [Q-1:0]        y2,
    output logic                       ready,
    output logic [2**M-1:0]            dropped,
    output logic [2**M-1:0][W-1:0]     metrics
);

  localparam int S = 2 ** M;

  logic [3:0][Q-1:0] cost, held;
  logic              loaded;
  logic [S-1:0]        choice;
  logic [S-1:0][W-1:0] best;

  // The two output bits of the register contents r, as 2 v1 + v2.
  function automatic logic [1:0] outputs(input int r);
    outputs = {^(r & G1), ^(r & G2)};
  endfunction

  branch_metrics #(.Q(Q)) unit (.y1(y1), .y2(y2), .cost(cost));

  for (genvar s = 0; s < S; s++) begin : g_state
    acs2 #(.W(W), .B(Q)) unit (
        .metric0(metrics[(2*s) % S]),
        .metric1(metrics[(2*s) % S + 1]),
        .cost0  (held[outputs(2 * s)]),
        .cost1  (held[outputs(2 * s + 1)]),
        .metric (best[s]),
        .dropped(choice[s])
    );
  end

  always_ff @(posedge clk) begin
    held <= cost;
    if (reset) begin
      loaded  <= 1'b0;
      ready   <= 1'b0;
      metrics <= '0;
      dropped <= '0;
    end else begin
      loaded <= enable;
      ready  <= loaded;
      if (loaded) begin
        metrics <= best;
        dropped <= choice;
      end
    end
  end

endmodule
