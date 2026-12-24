// rs_divider.sv
//
// Value unit: value = high / odd in GF(2^M), with rows of registers cut into it.
// The inverse of odd is built by the chain of gf_inv.sv, which for M = 8 is four
// multiplications with squarings between them, and a last multiplication by high
// follows. Without registers the unit is one long path. After multiplication j
// of the chain, counted from 0, there is a place where a row of registers can
// stand, and bit j of CUT says whether one does. The highest place lies between
// the end of the inverter and the last multiplication.
//
//     M = 8: places 0, 1, 2, 3        M = 4: places 0, 1
//
// A row holds everything that later steps need: the product so far, the odd sum
// (which the chain multiplies in again) and the high sum. The answer is therefore
// late by as many clocks as CUT has ones, and a new pair may enter every clock.
// For odd = 0 the answer is 0, as in gf_inv.sv.
//
// From "Lab: Decoder Design Space" in Error Correction Coding.
// Needs gf_pkg.sv, gf_sqr.sv and gf_mul.sv from hdl/gf. Synthesizable.

module rs_divider #(
    parameter int          M    = 8,
    parameter logic [63:0] POLY = 64'h11D,
    parameter logic [15:0] CUT  = 16'h0
) (
    input  logic         clk,
    input  logic [M-1:0] high,
    input  logic [M-1:0] odd,
    output logic [M-1:0] value
);

    localparam int N     = M - 1;             // the chain ends at g_N
    localparam int NB    = $clog2(N + 1);
    localparam int STEPS = NB - 1;
    localparam int MULS  = STEPS + $countones(N) - 1;   // multiplications in the chain

    // Stage j holds the values just after place j-1, and stage 0 the inputs.
    logic [MULS:0][M-1:0] g, a, h;
    logic [MULS-1:0][M-1:0] product;          // result of multiplication j
    assign g[0] = odd;
    assign a[0] = odd;
    assign h[0] = high;

    for (genvar j = 0; j < MULS; j++) begin : g_place
        logic [M-1:0] kept;
        if (j == MULS - 1) begin : g_final    // the last squaring ends the inverter
            gf_sqr #(.M(M), .POLY(POLY)) u_last (.a(product[j]), .c(kept));
        end else begin : g_inside
            assign kept = product[j];
        end
        if (CUT[j]) begin : g_row
            always_ff @(posedge clk) begin
                g[j + 1] <= kept;
                a[j + 1] <= a[j];
                h[j + 1] <= h[j];
            end
        end else begin : g_wire
            assign g[j + 1] = kept;
            assign a[j + 1] = a[j];
            assign h[j + 1] = h[j];
        end
    end

    for (genvar s = 0; s < STEPS; s++) begin : g_step
        localparam int I = NB - 2 - s;        // the bit of N this step reads
        localparam int K = N >> (I + 1);      // the step starts from g_K
        // Its first multiplication: one for each earlier step, and one more for
        // each earlier step whose bit of N is 1.
        localparam int J = s + $countones(N >> (I + 1)) - 1;
        logic [M-1:0] sq [K + 1];             // g_K squared 0, 1, ..., K times
        assign sq[0] = g[J];
        for (genvar r = 0; r < K; r++) begin : g_sq
            gf_sqr #(.M(M), .POLY(POLY)) u_sqr (.a(sq[r]), .c(sq[r + 1]));
        end
        gf_mul #(.M(M), .POLY(POLY)) u_double (.a(sq[K]), .b(sq[0]), .c(product[J]));
        if (((N >> I) & 1) == 1) begin : g_one
            logic [M-1:0] twice;
            gf_sqr #(.M(M), .POLY(POLY)) u_sqr (.a(g[J + 1]), .c(twice));
            gf_mul #(.M(M), .POLY(POLY)) u_add (.a(twice), .b(a[J + 1]), .c(product[J + 1]));
        end
    end

    gf_mul #(.M(M), .POLY(POLY)) u_value (.a(h[MULS]), .b(g[MULS]), .c(value));

    // With CUT = 0 the unit is combinational and the clock goes nowhere.
    logic unused;
    assign unused = &{1'b0, clk, a[MULS]};

endmodule
