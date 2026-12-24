// saturating_combiner.sv
//
// Adds a received soft value of W bits to the stored sum of S bits, both in two's
// complement, and holds the result between -(2^(S-1)-1) and 2^(S-1)-1. The range
// is symmetric, so the magnitude of a stored sum fits into S-1 bits. first is 1
// for the first copy, and the old content of the memory is then ignored.
//
// From "Soft and Product Decoder Architecture" in Error Correction Coding.
// Combinational and synthesizable.

module saturating_combiner #(
    parameter int W = 4,    // bits of a received value
    parameter int S = 5     // bits of a stored sum, at least W
) (
    input  logic                first,
    input  logic signed [W-1:0] received,
    input  logic signed [S-1:0] stored,
    output logic signed [S-1:0] combined
);
    localparam logic signed [S:0] TOP = (S + 1)'((1 << (S - 1)) - 1);

    logic signed [S:0] sum;

    always_comb begin
        sum = (S + 1)'(received) + (first ? '0 : (S + 1)'(stored));
        if (sum > TOP)       combined = S'(TOP);
        else if (sum < -TOP) combined = S'(-TOP);
        else                 combined = S'(sum);
    end
endmodule
