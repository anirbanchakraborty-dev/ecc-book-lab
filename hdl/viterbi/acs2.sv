// acs2.sv
//
// From "Viterbi Decoder Architecture" in Error Correction Coding.
// Combinational and synthesizable.
//
// Add, compare and select for one state and one tick. metric0 belongs to the predecessor that drops a
// 0 and metric1 to the one that drops a 1. The path metrics are kept modulo 2^W, and the sign bit of
// the difference of the two sums decides. That is right as long as the true sums differ by at most
// 2^(W-1) - 1. Equal sums keep the branch that drops a 0.

module acs2 #(
    parameter int W = 6,
    parameter int B = 3
) (
    input  logic [W-1:0] metric0,
    input  logic [W-1:0] metric1,
    input  logic [B-1:0] cost0,
    input  logic [B-1:0] cost1,
    output logic [W-1:0] metric,
    output logic         dropped
);

  logic [W-1:0] sum0, sum1, gap;

  always_comb begin
    sum0    = metric0 + W'(cost0);
    sum1    = metric1 + W'(cost1);
    gap     = sum1 - sum0;
    dropped = gap[W-1];
    metric  = dropped ? sum1 : sum0;
  end

endmodule
