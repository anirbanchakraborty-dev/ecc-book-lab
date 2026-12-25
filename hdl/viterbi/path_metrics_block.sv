// path_metrics_block.sv
//
// From "Project: A Viterbi Decoder" in Error Correction Coding.
// Synthesizable, with one clock and a synchronous reset.
//
// The path metrics of path_metrics2 for blocks that start in the zero state. known marks the pairs of
// the first M ticks of a block. In these ticks every state keeps the branch that drops a 0, so all
// survivors lead back to state 0 at the start of the block, whatever the other metrics hold. The two
// operands of the losing side are then replaced by those of the winning side, and acs2 keeps a tie.
// A reset clears the metric of state 0 only to have a defined start. No metric needs a reset, because
// after M such ticks every metric is that of state 0 plus the cost of a path. Timing and the order of dropped are those of
// path_metrics2: a pair reaches the decisions at the second clock edge, where ready marks it.

module path_metrics_block #(
    parameter int M  = 6,
    parameter int G1 = 'o171,
    parameter int G2 = 'o133,
    parameter int Q  = 4,
    parameter int W  = 8
) (
    input  logic                clk,
    input  logic                reset,
    input  logic                enable,
    input  logic                known,
    input  logic signed [Q-1:0] y1,
    input  logic signed [Q-1:0] y2,
    output logic                ready,
    output logic [2**M-1:0]     dropped
);

  localparam int S = 2 ** M;

  logic [3:0][Q-1:0]   cost, held;
  logic                loaded, forced;
  logic [S-1:0]        choice;
  logic [S-1:0][W-1:0] metrics, best;

  // The two output bits of the register contents r, as 2 v1 + v2.
  function automatic logic [1:0] outputs(input int r);
    outputs = {^(r & G1), ^(r & G2)};
  endfunction

  branch_metrics #(.Q(Q)) u_costs (.y1(y1), .y2(y2), .cost(cost));

  for (genvar s = 0; s < S; s++) begin : g_state
    logic [W-1:0] metric0, metric1;
    logic [Q-1:0] cost0, cost1;
    assign metric0 = metrics[(2*s) % S];
    assign cost0   = held[outputs(2 * s)];
    assign metric1 = forced ? metric0 : metrics[(2*s) % S + 1];
    assign cost1   = forced ? cost0 : held[outputs(2 * s + 1)];
    acs2 #(.W(W), .B(Q)) u_acs (
        .metric0, .metric1, .cost0, .cost1, .metric(best[s]), .dropped(choice[s]));
  end

  always_ff @(posedge clk) begin
    held   <= cost;
    forced <= known;
    loaded <= enable & ~reset;
    ready  <= loaded & ~reset;
    if (loaded) begin
      metrics <= best;
      dropped <= choice;
    end
    if (reset) metrics[0] <= '0;
  end

endmodule
