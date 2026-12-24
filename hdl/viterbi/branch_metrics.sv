// branch_metrics.sv
//
// From "Viterbi Decoder Architecture" in Error Correction Coding.
// Combinational and synthesizable.
//
// The four branch metrics of one tick of a rate 1/2 code. y1 and y2 are the quantized received values
// in two's complement, from -(2^(Q-1)-1) to 2^(Q-1)-1. The code -2^(Q-1) is not a level and must not
// be sent. A branch pays the magnitude of each value whose sign contradicts its output bit, where a 0
// is sent as a positive pulse. cost[c] belongs to the output bits c = 2 v1 + v2.

module branch_metrics #(
    parameter int Q = 3
) (
    input  logic signed [Q-1:0]      y1,
    input  logic signed [Q-1:0]      y2,
    output logic        [3:0][Q-1:0] cost
);

  logic [Q-1:0] size1, size2;
  logic [Q-1:0] zero1, one1, zero2, one2;

  always_comb begin
    size1   = y1[Q-1] ? Q'(-y1) : Q'(y1);
    size2   = y2[Q-1] ? Q'(-y2) : Q'(y2);
    zero1   = y1[Q-1] ? size1 : '0;
    one1    = y1[Q-1] ? '0 : size1;
    zero2   = y2[Q-1] ? size2 : '0;
    one2    = y2[Q-1] ? '0 : size2;
    cost[0] = zero1 + zero2;
    cost[1] = zero1 + one2;
    cost[2] = one1 + zero2;
    cost[3] = one1 + one2;
  end

endmodule
