// syndrome_extended.sv
//
// The 11 syndrome bits of a word of the extended (32, 21) code, one bit of the
// word per clock:
//
//     parity = sum of all 32 bits
//     s1     = sum of the labels X of the positions that hold a 1
//     s3     = sum of X^3 over the same positions
//
// The first 31 bits come with the highest power of a first, so Horner's rule
// gives s1 and s3 with one constant multiplier each. The overall parity bit has
// the label 0 and adds nothing to s1 and s3. Both registers hold in its clock,
// which is what `last` is for.
//
// From "Project: A Chase Decoder" in Error Correction Coding.
// Needs gf_pkg.sv and gf_cmul.sv. Synthesizable. No reset: `first` starts a word.

module syndrome_extended (
    input  logic        clk,
    input  logic        first,
    input  logic        last,
    input  logic        z,
    output logic [10:0] syndrome     // {parity, s1, s3}
);
    localparam logic [63:0] POLY = 64'h25;    // x^5 + x^2 + 1

    logic       parity;
    logic [4:0] s1, s3, s1_old, s3_old, s1_up, s3_up;

    assign s1_old = first ? '0 : s1;
    assign s3_old = first ? '0 : s3;

    gf_cmul #(.M(5), .POLY(POLY), .G(64'd2)) u_a1 (.b(s1_old), .c(s1_up));
    gf_cmul #(.M(5), .POLY(POLY), .G(64'd8)) u_a3 (.b(s3_old), .c(s3_up));

    always_ff @(posedge clk) begin
        parity <= (parity && !first) ^ z;
        if (!last) begin
            s1 <= s1_up ^ {4'b0, z};
            s3 <= s3_up ^ {4'b0, z};
        end
    end

    assign syndrome = {parity, s1, s3};
endmodule
