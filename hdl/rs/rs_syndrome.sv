// rs_syndrome.sv
//
// Syndrome unit of a Reed-Solomon decoder, one symbol a clock. The received
// symbols arrive with the highest power of x first, and cell i evaluates the
// received polynomial at alpha^(B+i) by Horner's rule:
//
//     S_i  <-  alpha^(B+i) S_i + data
//
// On the first symbol of a word the feedback is switched off, so the cell
// starts again from that symbol. No clock is needed to clear the registers, and
// a word may therefore follow the one before it without a gap. After the last
// symbol the registers hold the 2T syndromes for one clock at least, which is
// when the solver copies them.
//
// From "Project: A Reed-Solomon Decoder" in Error Correction Coding.
// Needs gf_pkg.sv and gf_cmul.sv from hdl/gf. Synthesizable.

module rs_syndrome #(
    parameter int          M    = 4,          // symbols of M bits, field GF(2^M)
    parameter logic [63:0] POLY = 64'h13,     // the field polynomial, alpha = x
    parameter int          T    = 2,          // corrects up to T symbols
    parameter int          B    = 1           // the roots are alpha^B .. alpha^(B+2T-1)
) (
    input  logic                    clk,
    input  logic                    take,     // a symbol of a word is present
    input  logic                    first,    // and it is the first of the word
    input  logic [M-1:0]            data,
    output logic [2*T-1:0][M-1:0]   synd      // synd[i] = S_(B+i)
);

    localparam int Q = (1 << M) - 1;          // alpha^Q = 1

    for (genvar i = 0; i < 2 * T; i++) begin : g_cell
        logic [M-1:0] fed;                    // alpha^(B+i) times the register
        gf_cmul #(.M(M), .POLY(POLY),
                  .G(gf_pkg::times_x_pow(64'd1, (B + i) % Q, M, POLY)))
            u_mul (.b(synd[i]), .c(fed));

        always_ff @(posedge clk)
            if (take) synd[i] <= data ^ (first ? '0 : fed);
    end

endmodule
