// gf_mul_digit.sv
//
// Digit-serial multiplier for GF(2^m): the registers and the count around
// gf_mul_digit_step.sv. A clock with start = 1 loads a and b and clears c.
// Each later clock runs one step on the top D bits of b and shifts b left by
// D places, so after m/D clocks c holds a times b and done is 1. Holding start
// at 0 after that keeps c unchanged.
//
// The registers are a (m bits), b (m bits), c (m bits) and a count of the
// steps still to run, ceil(log2(m/D + 1)) bits, so the flip-flop count is
// 3m + ceil(log2(m/D + 1)). D must divide m. There is no reset: done is
// meaningful once start has been seen.
//
// From "Lab: Area and Delay of GF Multipliers" in Error Correction Coding.
// Needs gf_mul_digit_step.sv. Synthesizable.

module gf_mul_digit #(
    parameter int          M    = 8,          // the field is GF(2^M), 2 <= M <= 32
    parameter logic [63:0] POLY = 64'h11B,    // p(x), of degree M, irreducible
    parameter int          D    = 1           // digit size, D divides M
) (
    input  logic         clk,
    input  logic         start,               // load a and b, clear c
    input  logic [M-1:0] a,
    input  logic [M-1:0] b,
    output logic [M-1:0] c,                   // a times b once done is 1
    output logic         done
);

    localparam int STEPS = M / D;
    localparam int CW    = $clog2(STEPS + 1);

    logic [M-1:0]  a_r, b_r, c_r, c_next;
    logic [CW-1:0] left;                      // steps still to run

    gf_mul_digit_step #(.M(M), .POLY(POLY), .D(D)) u_step (
        .c_in(c_r), .a(a_r), .digit(b_r[M-1 -: D]), .c_out(c_next)
    );

    always_ff @(posedge clk) begin
        if (start) begin
            a_r  <= a;
            b_r  <= b;
            c_r  <= '0;
            left <= CW'(STEPS);
        end else if (left != '0) begin
            c_r  <= c_next;
            b_r  <= b_r << D;
            left <= left - 1'b1;
        end
    end

    assign c    = c_r;
    assign done = (left == '0);

endmodule
