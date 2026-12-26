// extrinsic_value.sv
//
// From "Project: A Max-Log-MAP SISO Decoder" in Error Correction Coding.
// Synthesizable, with one clock and no reset.
//
// The extrinsic value of one place from the forward metrics in front of it, the backward metrics
// behind it and its values v and q. The result leaves four clocks after the metrics enter. bit_out is
// the decision from v plus the whole extrinsic value, and e is three quarters of that value, rounded
// to the nearest integer with halves away from 0 and limited to the range of V bits without its lowest
// number.

module extrinsic_value #(
    parameter int V = 8,
    parameter int Q = 6,
    parameter int W = 11
) (
    input  logic                     clk,
    input  logic signed [V-1:0]      v,
    input  logic signed [Q-1:0]      q,
    input  logic        [7:0][W-1:0] alpha,
    input  logic        [7:0][W-1:0] beta,
    output logic signed [V-1:0]      e,
    output logic                     bit_out
);

  localparam int TOP = (1 << (V - 1)) - 1;

  function automatic logic [W-1:0] larger(input logic [W-1:0] a, input logic [W-1:0] b);
    logic [W-1:0] difference;
    difference = a - b;
    larger = difference[W-1] ? b : a;
  endfunction

  // first clock: the sums of the sixteen branches, without v
  logic [1:0][7:0][W-1:0] sum, sum_q;
  for (genvar u = 0; u < 2; u++) begin : message
    for (genvar s = 0; s < 8; s++) begin : state
      localparam int N = (u + s / 2 + s) % 2;
      localparam int Z = (N + s / 4 + s) % 2;
      assign sum[u][s] = alpha[s] + beta[4 * N + s / 2] + (Z == 0 ? W'(q) : '0);
    end
  end

  // second and third clock: the largest sum for each message bit, then their difference
  logic [1:0][1:0][W-1:0] pair, pair_q;
  logic signed [W-1:0]    whole, whole_q;
  logic signed [V-1:0]    v_1, v_2, v_3;
  always_comb begin
    for (int u = 0; u < 2; u++)
      for (int h = 0; h < 2; h++)
        pair[u][h] = larger(larger(sum_q[u][4 * h], sum_q[u][4 * h + 1]),
                            larger(sum_q[u][4 * h + 2], sum_q[u][4 * h + 3]));
    whole = larger(pair_q[0][0], pair_q[0][1]) - larger(pair_q[1][0], pair_q[1][1]);
  end

  // fourth clock: the decision and three quarters of the value
  logic signed [W+1:0] triple, scaled;
  logic signed [W:0]   total;
  always_comb begin
    triple = (W + 2)'(whole_q) + ((W + 2)'(whole_q) <<< 1);
    scaled = (triple + (whole_q[W-1] ? (W + 2)'(1) : (W + 2)'(2))) >>> 2;
    total  = (W + 1)'(whole_q) + (W + 1)'(v_3);
  end

  always_ff @(posedge clk) begin
    sum_q   <= sum;
    pair_q  <= pair;
    whole_q <= whole;
    v_1     <= v;
    v_2     <= v_1;
    v_3     <= v_2;
    bit_out <= total[W];
    e       <= int'(scaled) > TOP ? V'(TOP) : int'(scaled) < -TOP ? V'(-TOP) : V'(scaled);
  end

endmodule
