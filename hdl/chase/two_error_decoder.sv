// two_error_decoder.sv
//
// Hard decoder of the extended (32, 21) code. From the syndrome of a word it
// finds the codeword within distance 2, or reports that there is none.
//
//     parity 0, s1 = s3 = 0                     no error
//     parity 1, s3 = s1^3                       one error, at the label s1
//     parity 0, s1 != 0, trace of k is 0        two errors, at s1 y and s1 y + s1
//     anything else                             no codeword within distance 2
//
// Here k = (s3 + s1^3) / s1^3, and y = k + k^4 + k^16 is the half-trace of k,
// which solves y^2 + y = k when the trace of k is 0. The label 0 is the overall
// parity bit, and it needs no case of its own.
//
// Two clocks from input to output, one result per clock. The first clock forms k
// with two multipliers and one inverter, the second forms the labels with one
// multiplier.
//
// From "Project: A Chase Decoder" in Error Correction Coding.
// Needs gf_pkg.sv, gf_sqr.sv, gf_mul.sv and gf_inv.sv. Synthesizable. No reset.

module two_error_decoder (
    input  logic        clk,
    input  logic [10:0] syndrome,    // {parity, s1, s3}
    output logic        found,
    output logic        flip1,       // the bit at x1 is wrong
    output logic        flip2,       // the bit at x2 is wrong
    output logic [4:0]  x1,
    output logic [4:0]  x2
);
    localparam logic [63:0] POLY = 64'h25;    // x^5 + x^2 + 1

    // First clock: k and the case.
    logic       parity;
    logic [4:0] s1, s3, square, cube, excess, inverse, k_next;
    logic [4:0] k, s1_held;
    logic       none, one, pair;

    assign {parity, s1, s3} = syndrome;
    assign excess = s3 ^ cube;

    gf_sqr #(.M(5), .POLY(POLY)) u_square  (.a(s1), .c(square));
    gf_mul #(.M(5), .POLY(POLY)) u_cube    (.a(square), .b(s1), .c(cube));
    gf_inv #(.M(5), .POLY(POLY)) u_inverse (.a(cube), .c(inverse));
    gf_mul #(.M(5), .POLY(POLY)) u_divide  (.a(excess), .b(inverse), .c(k_next));

    always_ff @(posedge clk) begin
        k       <= k_next;
        s1_held <= s1;
        none    <= !parity && (s1 == '0) && (s3 == '0);
        one     <= parity && (excess == '0);
        pair    <= !parity && (s1 != '0);
    end

    // Second clock: the half-trace and the two labels.
    logic [4:0] k2, k4, k8, k16, y, trace, low;
    logic       solved;

    gf_sqr #(.M(5), .POLY(POLY)) u_k2  (.a(k),  .c(k2));
    gf_sqr #(.M(5), .POLY(POLY)) u_k4  (.a(k2), .c(k4));
    gf_sqr #(.M(5), .POLY(POLY)) u_k8  (.a(k4), .c(k8));
    gf_sqr #(.M(5), .POLY(POLY)) u_k16 (.a(k8), .c(k16));

    assign y      = k ^ k4 ^ k16;
    assign trace  = y ^ k2 ^ k8;             // the element 0 or the element 1
    assign solved = pair && !trace[0];

    gf_mul #(.M(5), .POLY(POLY)) u_label (.a(s1_held), .b(y), .c(low));

    always_ff @(posedge clk) begin
        found <= none || one || solved;
        flip1 <= solved;
        flip2 <= one || solved;
        x1    <= low;
        x2    <= low ^ s1_held;              // with one error y is 0, so this is s1
    end
endmodule
