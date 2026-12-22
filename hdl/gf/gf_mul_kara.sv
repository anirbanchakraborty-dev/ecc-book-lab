// gf_mul_kara.sv
//
// Bit-parallel multiplier for GF(2^m) that forms the carry-less product with
// one level of the Karatsuba-Ofman split and then reduces it modulo p(x) the
// way gf_mul_school.sv does. Each factor is cut into a low and a high half of
// n = m/2 bits, a = A0 + x^n A1 and b = B0 + x^n B1, and three half-size
// schoolbook products are formed:
//
//     P0 = A0 B0,   P2 = A1 B1,   P1 = (A0 + A1)(B0 + B1)
//
// The product is d = P0 + x^n (P0 + P1 + P2) + x^(2n) P2. Positions n .. 2n-2
// and 2n .. 3n-2 of d both need P0_(n+i) + P2_i, so that sum S_i is built
// once and used twice, the shared form of the split. For m = 8 the circuit has
// 3 x 16 = 48 AND gates and 3 x 9 + 2n + (n - 1) + 4(n - 1) + 2 = 52 XOR gates
// before the reduction.
//
// It computes the same function as gf_mul.sv and gf_mul_school.sv. M must be
// even.
//
// From "Lab: Area and Delay of GF Multipliers" in Error Correction Coding.
// Needs gf_pkg.sv. Synthesizable. Purely combinational.

module gf_mul_kara #(
    parameter int          M    = 8,          // the field is GF(2^M), M even, 4 <= M <= 32
    parameter logic [63:0] POLY = 64'h11B     // p(x), of degree M, irreducible
) (
    input  logic [M-1:0] a,
    input  logic [M-1:0] b,
    output logic [M-1:0] c                    // a times b in GF(2^M)
);

    localparam int N = M / 2;                 // the half width n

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

    logic [N-1:0]   a0, a1, b0, b1, as, bs;   // halves and half sums
    logic [2*N-2:0] p0, p1, p2;               // the three half-size products
    logic [N-2:0]   s;                        // shared overlap sums P0_(n+i) + P2_i
    logic [2*M-2:0] d;                        // the unreduced product

    always_comb begin
        a0 = a[N-1:0];
        a1 = a[M-1:N];
        b0 = b[N-1:0];
        b1 = b[M-1:N];
        as = a0 ^ a1;
        bs = b0 ^ b1;
        p0 = '0;
        p1 = '0;
        p2 = '0;
        for (int i = 0; i < N; i++)
            for (int j = 0; j < N; j++) begin
                p0[i + j] = p0[i + j] ^ (a0[i] & b0[j]);
                p1[i + j] = p1[i + j] ^ (as[i] & bs[j]);
                p2[i + j] = p2[i + j] ^ (a1[i] & b1[j]);
            end
    end

    always_comb begin
        for (int i = 0; i <= N - 2; i++) s[i] = p0[N + i] ^ p2[i];
        d[N-1:0] = p0[N-1:0];
        for (int i = 0; i <= N - 2; i++) d[N + i] = s[i] ^ p0[i] ^ p1[i];
        d[2*N-1] = p1[N-1] ^ p0[N-1] ^ p2[N-1];
        for (int i = 0; i <= N - 2; i++) d[2*N + i] = s[i] ^ p1[N + i] ^ p2[N + i];
        for (int k = 3 * N - 1; k <= 4 * N - 2; k++) d[k] = p2[k - 2*N];
    end

    always_comb begin
        c = d[M-1:0];
        for (int k = M; k <= 2 * M - 2; k++) c = c ^ ({M{d[k]}} & RED[(k - M) * M +: M]);
    end

endmodule
