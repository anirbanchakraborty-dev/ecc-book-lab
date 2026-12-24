// acs4.sv
//
// From "Viterbi Decoder Architecture" in Error Correction Coding.
// Combinational and synthesizable.
//
// Add, compare and select for one state and two ticks. Input i = 2x + y belongs to the path that drops
// the bit y at the first tick and the bit x at the second. The path metrics are kept modulo 2^W, and
// each comparison reads the sign bit of a difference, which is right as long as any two of the four
// true sums differ by at most 2^(W-1) - 1. Of equal sums the one with the smallest i is kept, which is
// the choice that two units acs2 in a row would make.
//
// With PARALLEL = 1 six differences are formed at once. With PARALLEL = 0 the winners of two
// comparisons meet in a third.

module acs4 #(
    parameter int W = 6,
    parameter int B = 4,
    parameter int PARALLEL = 1
) (
    input  logic [3:0][W-1:0] metrics,
    input  logic [3:0][B-1:0] costs,
    output logic [W-1:0]      metric,
    output logic [1:0]        dropped
);

  logic [3:0][W-1:0] sum;

  always_comb for (int i = 0; i < 4; i++) sum[i] = metrics[i] + W'(costs[i]);

  if (PARALLEL == 1) begin : g_parallel
    logic [W-1:0] gap10, gap20, gap30, gap21, gap31, gap32;
    logic [3:0]   wins;
    always_comb begin
      gap10      = sum[1] - sum[0];
      gap20      = sum[2] - sum[0];
      gap30      = sum[3] - sum[0];
      gap21      = sum[2] - sum[1];
      gap31      = sum[3] - sum[1];
      gap32      = sum[3] - sum[2];
      wins[0]    = ~gap10[W-1] & ~gap20[W-1] & ~gap30[W-1];
      wins[1]    = gap10[W-1] & ~gap21[W-1] & ~gap31[W-1];
      wins[2]    = gap20[W-1] & gap21[W-1] & ~gap32[W-1];
      wins[3]    = gap30[W-1] & gap31[W-1] & gap32[W-1];
      metric     = ({W{wins[0]}} & sum[0]) | ({W{wins[1]}} & sum[1])
                 | ({W{wins[2]}} & sum[2]) | ({W{wins[3]}} & sum[3]);
      dropped[1] = wins[2] | wins[3];
      dropped[0] = wins[1] | wins[3];
    end
  end else begin : g_tree
    logic [W-1:0] gap10, gap32, low, high, last;
    always_comb begin
      gap10      = sum[1] - sum[0];
      gap32      = sum[3] - sum[2];
      low        = gap10[W-1] ? sum[1] : sum[0];
      high       = gap32[W-1] ? sum[3] : sum[2];
      last       = high - low;
      metric     = last[W-1] ? high : low;
      dropped[1] = last[W-1];
      dropped[0] = last[W-1] ? gap32[W-1] : gap10[W-1];
    end
  end

endmodule
