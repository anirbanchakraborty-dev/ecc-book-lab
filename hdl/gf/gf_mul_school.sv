// gf_mul_school.sv
//
// Bit-parallel multiplier for GF(2^m) in two steps, the schoolbook form: first
// the carry-less product d(x) = a(x) b(x) of degree up to 2m - 2, whose
// coefficient d_k is the XOR of every a_i b_j with i + j = k, then the
// reduction modulo p(x), which adds the fixed vector x^k mod p(x) into the
// result for every k >= m with d_k = 1:
//
//     c = (d_0 ... d_(m-1))  +  sum over k = m .. 2m-2 of  d_k (x^k mod p)
//
// It computes the same function as gf_mul.sv by a different circuit, which is
// what lets the formal proof in formal/gf/ check one against the other.
//
// BUG = 1 plants a fault on purpose: the AND gate for a_0 b_0 is left out of
// d_0. The product is then wrong exactly when a_0 = b_0 = 1, on one pair in
// four, and the bench and the proof must both find it.
//
// From "Project: GF Arithmetic Library" in Error Correction Coding.
// Needs gf_pkg.sv. Synthesizable. Purely combinational.

module gf_mul_school #(
    parameter int          M    = 8,          // the field is GF(2^M), 2 <= M <= 32
    parameter logic [63:0] POLY = 64'h11B,    // p(x), of degree M, irreducible
    parameter int          BUG  = 0           // 0 is the intended circuit; 1 drops a_0 b_0
) (
    input  logic [M-1:0] a,
    input  logic [M-1:0] b,
    output logic [M-1:0] c                    // a times b in GF(2^M)
);

    // RED holds x^k mod p(x) for k = M .. 2M-2, one M-bit slice per k.
    function automatic logic [(M-1)*M-1:0] reduction_table();
        logic [(M-1)*M-1:0] t;
        t = '0;
        for (int k = M; k <= 2 * M - 2; k++) begin
            t[(k - M) * M +: M] = M'(gf_pkg::times_x_pow(64'd1, k, M, POLY));
        end
        reduction_table = t;
    endfunction

    localparam logic [(M-1)*M-1:0] RED = reduction_table();

    logic [2*M-2:0] d;                        // the unreduced product

    always_comb begin
        d = '0;
        for (int i = 0; i < M; i++)
            for (int j = 0; j < M; j++)
                if (!(BUG == 1 && i == 0 && j == 0)) d[i + j] = d[i + j] ^ (a[i] & b[j]);
    end

    always_comb begin
        c = d[M-1:0];
        for (int k = M; k <= 2 * M - 2; k++) c = c ^ ({M{d[k]}} & RED[(k - M) * M +: M]);
    end

endmodule
