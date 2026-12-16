// gf_mul.sv
//
// Bit-parallel multiplier for GF(2^m) in the polynomial basis, in the matrix
// form of Mastrovito: c = M(a) b, where column j of the m x m matrix M(a) is
// x^j a reduced modulo p(x). Column 0 is a itself, and each later column is the
// one before multiplied by x, which is a shift up by one place followed, when
// the bit shifted out is 1, by adding the low m bits of p(x). The product is
// then the sum of the columns whose b bit is 1:
//
//     c = b_0 a  +  b_1 (x a mod p)  +  ...  +  b_(m-1) (x^(m-1) a mod p)
//
// Every sum is an XOR and every b_j select is an AND, so the module is one
// layer of AND gates under trees of XOR gates. In GF(16) with p(x) = x^4 + x + 1,
// a = 1101 and b = 1011 (bit 3 first) give c = 0110.
//
// From "Project: GF Arithmetic Library" in Error Correction Coding.
// Needs nothing else. Synthesizable. Purely combinational.

module gf_mul #(
    parameter int          M    = 8,          // the field is GF(2^M), 2 <= M <= 32
    parameter logic [63:0] POLY = 64'h11B     // p(x), of degree M, irreducible
) (
    input  logic [M-1:0] a,
    input  logic [M-1:0] b,
    output logic [M-1:0] c                    // a times b in GF(2^M)
);

    logic [M-1:0] col [M];                    // col[j] = x^j a mod p(x)

    assign col[0] = a;
    for (genvar j = 1; j < M; j++) begin : g_col
        assign col[j] = {col[j-1][M-2:0], 1'b0} ^ ({M{col[j-1][M-1]}} & POLY[M-1:0]);
    end

    always_comb begin
        c = '0;
        for (int j = 0; j < M; j++) c = c ^ ({M{b[j]}} & col[j]);
    end

endmodule
