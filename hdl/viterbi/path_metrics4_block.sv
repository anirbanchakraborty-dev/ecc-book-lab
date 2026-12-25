// path_metrics4_block.sv
//
// From "Lab: Viterbi Design Space" in Error Correction Coding.
// Synthesizable, with one clock and a synchronous reset.
//
// The path metrics of path_metrics4 for blocks that start in the zero state, as path_metrics_block has
// them for one tick per clock. y1a and y2a are the values of the first tick of a clock and y1b and y2b
// those of the second. known marks the first M/2 clocks of a block, so M is even. In these clocks every
// state keeps the path that drops a 0 at both ticks: all four paths of acs4 get the operands of path 0,
// and acs4 keeps path 0 of equal sums. A reset clears the metric of state 0 only to have a defined
// start. A clock's values reach the decisions at the second clock edge, where ready marks them.
// dropped[s] = 2x + y says that the survivor of state s drops the bit x at the second tick and the bit
// y at the first.

module path_metrics4_block #(
    parameter int M  = 6,
    parameter int G1 = 'o171,
    parameter int G2 = 'o133,
    parameter int Q  = 4,
    parameter int W  = 8,
    parameter int PARALLEL = 1
) (
    input  logic                 clk,
    input  logic                 reset,
    input  logic                 enable,
    input  logic                 known,
    input  logic signed [Q-1:0]  y1a,
    input  logic signed [Q-1:0]  y2a,
    input  logic signed [Q-1:0]  y1b,
    input  logic signed [Q-1:0]  y2b,
    output logic                 ready,
    output logic [2**M-1:0][1:0] dropped
);

  localparam int S = 2 ** M;

  logic [3:0][Q-1:0]   first, second;
  logic [15:0][Q:0]    held;
  logic                loaded, forced;
  logic [S-1:0][1:0]   choice;
  logic [S-1:0][W-1:0] metrics, best;

  // The two output bits of the register contents r, as 2 v1 + v2.
  function automatic logic [1:0] outputs(input int r);
    outputs = {^(r & G1), ^(r & G2)};
  endfunction

  branch_metrics #(.Q(Q)) unit_a (.y1(y1a), .y2(y2a), .cost(first));
  branch_metrics #(.Q(Q)) unit_b (.y1(y1b), .y2(y2b), .cost(second));

  for (genvar s = 0; s < S; s++) begin : g_state
    // the operands of path 0, which drops a 0 at both ticks
    localparam int LATER_0   = 2 * s;
    localparam int EARLIER_0 = 2 * (LATER_0 % S);
    logic [W-1:0]       metric_0;
    logic [Q:0]         price_0;
    logic [4*W-1:0]     used;
    logic [4*(Q+1)-1:0] paid;
    assign metric_0 = metrics[EARLIER_0%S];
    assign price_0  = held[{outputs(EARLIER_0), outputs(LATER_0)}];
    for (genvar i = 0; i < 4; i++) begin : g_path
      // the register contents of the second tick are 2s + x, and those of the first follow from the
      // state (2s + x) mod S between the ticks
      localparam int LATER   = 2 * s + i / 2;
      localparam int EARLIER = 2 * (LATER % S) + i % 2;
      assign used[W*i+:W]         = forced ? metric_0 : metrics[EARLIER%S];
      assign paid[(Q+1)*i+:(Q+1)] = forced ? price_0 : held[{outputs(EARLIER), outputs(LATER)}];
    end
    acs4 #(.W(W), .B(Q + 1), .PARALLEL(PARALLEL)) u_acs (
        .metrics(used), .costs(paid), .metric(best[s]), .dropped(choice[s]));
  end

  always_ff @(posedge clk) begin
    for (int a = 0; a < 4; a++)
      for (int b = 0; b < 4; b++) held[4*a+b] <= (Q + 1)'(first[a]) + (Q + 1)'(second[b]);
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
