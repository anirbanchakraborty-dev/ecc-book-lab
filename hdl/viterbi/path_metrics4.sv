// path_metrics4.sv
//
// From "Viterbi Decoder Architecture" in Error Correction Coding.
// Synthesizable, with one clock and a synchronous reset.
//
// The path metrics of path_metrics2 with two ticks for each clock with enable high. y1a and y2a are
// the values of the first tick and y1b and y2b those of the second. The sixteen sums of two branch
// metrics are registered, so four values reach the path metrics at the second clock edge.
// dropped[s] = 2x + y says that the survivor of state s drops the bit x at the second tick and the
// bit y at the first.

module path_metrics4 #(
    parameter int M  = 6,
    parameter int G1 = 'o171,
    parameter int G2 = 'o133,
    parameter int Q  = 3,
    parameter int W  = 6,
    parameter int PARALLEL = 1
) (
    input  logic                       clk,
    input  logic                       reset,
    input  logic                       enable,
    input  logic signed [Q-1:0]        y1a,
    input  logic signed [Q-1:0]        y2a,
    input  logic signed [Q-1:0]        y1b,
    input  logic signed [Q-1:0]        y2b,
    output logic                       ready,
    output logic [2**M-1:0][1:0]       dropped,
    output logic [2**M-1:0][W-1:0]     metrics
);

  localparam int S = 2 ** M;

  logic [3:0][Q-1:0] first, second;
  logic [15:0][Q:0]  held;
  logic              loaded;
  logic [S-1:0][1:0]   choice;
  logic [S-1:0][W-1:0] best;

  // The two output bits of the register contents r, as 2 v1 + v2.
  function automatic logic [1:0] outputs(input int r);
    outputs = {^(r & G1), ^(r & G2)};
  endfunction

  branch_metrics #(.Q(Q)) unit_a (.y1(y1a), .y2(y2a), .cost(first));
  branch_metrics #(.Q(Q)) unit_b (.y1(y1b), .y2(y2b), .cost(second));

  for (genvar s = 0; s < S; s++) begin : g_state
    logic [4*W-1:0]     from;
    logic [4*(Q+1)-1:0] price;
    for (genvar i = 0; i < 4; i++) begin : g_path
      // the register contents of the second tick are 2s + x, and those of the first follow from the
      // state (2s + x) mod S between the ticks
      localparam int LATER   = 2 * s + i / 2;
      localparam int EARLIER = 2 * (LATER % S) + i % 2;
      assign from[W*i+:W]          = metrics[EARLIER%S];
      assign price[(Q+1)*i+:(Q+1)] = held[{outputs(EARLIER), outputs(LATER)}];
    end
    acs4 #(.W(W), .B(Q + 1), .PARALLEL(PARALLEL)) unit (
        .metrics(from),
        .costs  (price),
        .metric (best[s]),
        .dropped(choice[s])
    );
  end

  always_ff @(posedge clk) begin
    for (int a = 0; a < 4; a++)
      for (int b = 0; b < 4; b++) held[4*a+b] <= (Q + 1)'(first[a]) + (Q + 1)'(second[b]);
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
