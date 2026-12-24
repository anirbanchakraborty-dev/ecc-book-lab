// rs_wide_syndrome.sv
//
// Syndrome unit for W symbols a clock. Cell i holds S_i, the received word at
// alpha^(B+i), and one symbol u changes it to S alpha^(B+i) + u. Doing that W
// times in one clock, for the symbols u_0, u_1, ..., u_(W-1) in the order in
// which they were sent, gives with x = alpha^(B+i)
//
//     S  <-  S x^W + u_0 x^(W-1) + u_1 x^(W-2) + ... + u_(W-1).
//
// Every factor is a constant, so a cell has W constant multipliers, a sum and
// one register. The number of registers does not depend on W, and W = 1 is the
// unit of rs_syndrome.sv.
//
// From "Lab: Decoder Design Space" in Error Correction Coding.
// Needs gf_pkg.sv and gf_cmul.sv from hdl/gf. Synthesizable.

module rs_wide_syndrome #(
    parameter int          M    = 4,
    parameter logic [63:0] POLY = 64'h13,
    parameter int          T    = 2,
    parameter int          B    = 1,
    parameter int          W    = 1
) (
    input  logic                  clk,
    input  logic                  take,       // the row belongs to a word
    input  logic                  first,      // it is the first row of the word
    input  logic [W-1:0][M-1:0]   data,       // data[0] was sent first
    output logic [2*T-1:0][M-1:0] synd
);

    localparam int Q = (1 << M) - 1;

    for (genvar i = 0; i < 2 * T; i++) begin : g_cell
        logic [M-1:0] fed;                    // S x^W
        logic [M-1:0] term [W];               // u_l x^(W-1-l)
        gf_cmul #(.M(M), .POLY(POLY),
                  .G(gf_pkg::times_x_pow(64'd1, (W * (B + i)) % Q, M, POLY)))
            u_fed (.b(synd[i]), .c(fed));
        for (genvar l = 0; l < W; l++) begin : g_lane
            gf_cmul #(.M(M), .POLY(POLY),
                      .G(gf_pkg::times_x_pow(64'd1, ((W - 1 - l) * (B + i)) % Q, M, POLY)))
                u_term (.b(data[l]), .c(term[l]));
        end

        logic [M-1:0] sum;
        always_comb begin
            sum = '0;
            for (int l = 0; l < W; l++) sum = sum ^ term[l];
        end

        always_ff @(posedge clk)
            if (take) synd[i] <= sum ^ (first ? '0 : fed);
    end

endmodule
