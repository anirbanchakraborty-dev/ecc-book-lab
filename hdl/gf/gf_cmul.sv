// gf_cmul.sv
//
// Multiplier by a fixed constant G in GF(2^m), polynomial basis. It is the
// matrix form of gf_mul.sv with a = G frozen: column j of M(G) is the constant
// x^j G mod p(x), worked out at elaboration, so every AND gate of the general
// multiplier has one input tied to 0 or 1 and disappears, and each output bit
// is an XOR tree over the b bits whose row of M(G) holds a 1:
//
//     c = G b = sum over j of b_j (x^j G mod p)
//
// In GF(16) with p(x) = x^4 + x + 1 the constant 1001, which is alpha^14, gives
// c_0 = b_0 + b_1, c_1 = b_2, c_2 = b_3, c_3 = b_0: one XOR gate.
//
// From "Project: GF Arithmetic Library" in Error Correction Coding.
// Needs gf_pkg.sv. Synthesizable. Purely combinational.

module gf_cmul #(
    parameter int          M    = 8,          // the field is GF(2^M), 2 <= M <= 32
    parameter logic [63:0] POLY = 64'h11B,    // p(x), of degree M, irreducible
    parameter logic [63:0] G    = 64'h03      // the constant, below 2^M
) (
    input  logic [M-1:0] b,
    output logic [M-1:0] c                    // G times b in GF(2^M)
);

    // MG holds column j of M(G), x^j G mod p(x), as slice j.
    function automatic logic [M*M-1:0] constant_matrix();
        logic [M*M-1:0] t;
        t = '0;
        for (int j = 0; j < M; j++) begin
            t[j * M +: M] = M'(gf_pkg::times_x_pow(G, j, M, POLY));
        end
        constant_matrix = t;
    endfunction

    localparam logic [M*M-1:0] MG = constant_matrix();

    always_comb begin
        c = '0;
        for (int j = 0; j < M; j++) c = c ^ ({M{b[j]}} & MG[j * M +: M]);
    end

endmodule
