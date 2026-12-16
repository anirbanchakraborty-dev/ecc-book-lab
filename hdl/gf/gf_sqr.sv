// gf_sqr.sv
//
// Squarer for GF(2^m) in the polynomial basis. Squaring is linear over GF(2),
// because (u + v)^2 = u^2 + v^2 when 1 + 1 = 0, so a^2 is the sum of x^(2j)
// over the bits a_j that are 1:
//
//     c = a^2 = sum over j of a_j (x^(2j) mod p)
//
// Column j of the squaring matrix Q is the constant x^(2j) mod p(x), worked out
// at elaboration, so the module holds no AND gate at all, only an XOR tree for
// each output bit over the a bits whose row of Q holds a 1. In GF(16) with
// p(x) = x^4 + x + 1 that is c_0 = a_0 + a_2, c_1 = a_2, c_2 = a_1 + a_3 and
// c_3 = a_3: two XOR gates.
//
// From "Project: GF Arithmetic Library" in Error Correction Coding.
// Needs gf_pkg.sv. Synthesizable. Purely combinational.

module gf_sqr #(
    parameter int          M    = 8,          // the field is GF(2^M), 2 <= M <= 32
    parameter logic [63:0] POLY = 64'h11B     // p(x), of degree M, irreducible
) (
    input  logic [M-1:0] a,
    output logic [M-1:0] c                    // a squared in GF(2^M)
);

    // Q holds column j, x^(2j) mod p(x), as slice j.
    function automatic logic [M*M-1:0] squaring_matrix();
        logic [M*M-1:0] q;
        q = '0;
        for (int j = 0; j < M; j++) begin
            q[j * M +: M] = M'(gf_pkg::times_x_pow(64'd1, 2 * j, M, POLY));
        end
        squaring_matrix = q;
    endfunction

    localparam logic [M*M-1:0] Q = squaring_matrix();

    always_comb begin
        c = '0;
        for (int j = 0; j < M; j++) c = c ^ ({M{a[j]}} & Q[j * M +: M]);
    end

endmodule
