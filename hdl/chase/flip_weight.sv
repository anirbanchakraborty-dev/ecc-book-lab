// flip_weight.sv
//
// The weight of one candidate: the reliabilities of the positions that the test
// pattern flipped, plus those of the positions that the hard decoder flipped.
//
// This is the discrepancy when the two sets have no position in common. When they
// do, the bit is flipped twice and restored, and the sum is too large by twice its
// reliability. The same codeword has then been weighed correctly under an earlier
// pattern, so the larger sum can never win, and no position is compared here.
//
// From "Project: A Chase Decoder" in Error Correction Coding.
// Synthesizable. Purely combinational.

module flip_weight #(
    parameter int P  = 3,                       // least reliable positions
    parameter int RW = 4,                       // bits of a reliability
    parameter int DW = $clog2((P + 2) * ((1 << RW) - 1) + 1)
) (
    input  logic [P-1:0]         pattern,
    input  logic [P-1:0][RW-1:0] cell_r,
    input  logic                 flip1,
    input  logic                 flip2,
    input  logic [RW-1:0]        r1,
    input  logic [RW-1:0]        r2,
    output logic [DW-1:0]        weight
);
    always_comb begin
        weight = (flip1 ? DW'(r1) : '0) + (flip2 ? DW'(r2) : '0);
        for (int j = 0; j < P; j++)
            weight = weight + (pattern[j] ? DW'(cell_r[j]) : '0);
    end
endmodule
