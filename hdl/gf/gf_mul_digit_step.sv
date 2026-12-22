// gf_mul_digit_step.sv
//
// One clock of a digit-serial multiplier for GF(2^m) that reads b most
// significant digit first, D bits a clock. Given the running result c, the
// multiplicand a and the next digit (b_(D-1) ... b_0) of b, it returns
//
//     c_out = x^D c  +  sum over i = 0 .. D-1 of  b_i (x^i a)      mod p(x)
//
// Multiplying by x is a shift left by one place, and when the bit shifted out
// is 1 the low m bits of p(x) are added back in, which costs w - 2 XOR gates
// for a p(x) of w terms. The step forms x a, ..., x^(D-1) a that way, shifts
// c by D places that way, and adds D masked words into x^D c. That is D m AND
// gates and D m + (2D - 1)(w - 2) XOR gates. D = 1 is the bit-serial step.
//
// gf_mul_digit.sv puts the registers around it.
//
// From "Lab: Area and Delay of GF Multipliers" in Error Correction Coding.
// Needs nothing else. Synthesizable. Purely combinational.

module gf_mul_digit_step #(
    parameter int          M    = 8,          // the field is GF(2^M), 2 <= M <= 32
    parameter logic [63:0] POLY = 64'h11B,    // p(x), of degree M, irreducible
    parameter int          D    = 1           // digit size, 1 <= D <= M
) (
    input  logic [M-1:0] c_in,                // the running result
    input  logic [M-1:0] a,                   // the multiplicand
    input  logic [D-1:0] digit,               // the next D bits of b, b_(D-1) on the left
    output logic [M-1:0] c_out
);

    logic [M-1:0] ax [D];                     // ax[i] = x^i a mod p(x)
    logic [M-1:0] sh [D+1];                   // sh[i] = x^i c_in mod p(x)

    always_comb begin
        ax[0] = a;
        for (int i = 1; i < D; i++)
            ax[i] = {ax[i-1][M-2:0], 1'b0} ^ ({M{ax[i-1][M-1]}} & POLY[M-1:0]);
        sh[0] = c_in;
        for (int i = 1; i <= D; i++)
            sh[i] = {sh[i-1][M-2:0], 1'b0} ^ ({M{sh[i-1][M-1]}} & POLY[M-1:0]);
        c_out = sh[D];
        for (int i = 0; i < D; i++) c_out = c_out ^ ({M{digit[i]}} & ax[i]);
    end

endmodule
