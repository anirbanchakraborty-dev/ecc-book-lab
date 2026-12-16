// gf_inv.sv
//
// Inverter for GF(2^m) by the method of Itoh and Tsujii. Every nonzero a has
// a^(2^m - 1) = 1, so a^(-1) = a^(2^m - 2) = (a^(2^(m-1) - 1))^2. Writing
// g_k = a^(2^k - 1), two identities build g_(m-1) from g_1 = a:
//
//     g_(2k)   = (g_k)^(2^k) g_k      k squarings and one multiplication
//     g_(2k+1) = (g_(2k))^2 a         one squaring and one multiplication
//
// The module reads the bits of n = m - 1 from the top down. Before the step
// for bit i it holds g_k with k = n >> (i+1), the doubling turns that into
// g_(2k), and when bit i of n is 1 the second identity adds one. After the last
// bit it holds g_n, and one more squaring gives the inverse. For m = 8 the
// chain is g_1, g_2, g_3, g_6, g_7: four multiplications and, with the final
// one, seven squarings. For a = 0 every g_k is 0, so the output is 0.
//
// The squarings are gf_sqr.sv and the multiplications gf_mul.sv, chained
// without registers, so the module is one combinational cloud whose depth
// grows with the number of steps.
//
// From "Project: GF Arithmetic Library" in Error Correction Coding.
// Needs gf_pkg.sv, gf_sqr.sv and gf_mul.sv. Synthesizable. Purely combinational.

module gf_inv #(
    parameter int          M    = 8,          // the field is GF(2^M), 2 <= M <= 32
    parameter logic [63:0] POLY = 64'h11B     // p(x), of degree M, irreducible
) (
    input  logic [M-1:0] a,
    output logic [M-1:0] c                    // a^(-1), and 0 when a = 0
);

    localparam int N     = M - 1;             // the exponent chain ends at g_N
    localparam int NB    = $clog2(N + 1);     // bits in N; the top bit gives g_1
    localparam int STEPS = NB - 1;            // one step per lower bit

    logic [M-1:0] g [STEPS + 1];              // g[s] is g_k after s steps
    assign g[0] = a;

    for (genvar s = 0; s < STEPS; s++) begin : g_step
        localparam int I = NB - 2 - s;        // the bit of N this step reads
        localparam int K = N >> (I + 1);      // g[s] is g_K

        logic [M-1:0] sq [K + 1];             // sq[r] = g_K squared r times
        logic [M-1:0] dbl;                    // g_(2K)
        assign sq[0] = g[s];
        for (genvar r = 0; r < K; r++) begin : g_sq
            gf_sqr #(.M(M), .POLY(POLY)) u_sqr (.a(sq[r]), .c(sq[r + 1]));
        end
        gf_mul #(.M(M), .POLY(POLY)) u_dbl (.a(sq[K]), .b(g[s]), .c(dbl));

        if (((N >> I) & 1) == 1) begin : g_one
            logic [M-1:0] dbl_sq;             // g_(2K) squared
            gf_sqr #(.M(M), .POLY(POLY)) u_sqr (.a(dbl), .c(dbl_sq));
            gf_mul #(.M(M), .POLY(POLY)) u_add (.a(dbl_sq), .b(a), .c(g[s + 1]));
        end else begin : g_zero
            assign g[s + 1] = dbl;
        end
    end

    gf_sqr #(.M(M), .POLY(POLY)) u_last (.a(g[STEPS]), .c(c));

endmodule
