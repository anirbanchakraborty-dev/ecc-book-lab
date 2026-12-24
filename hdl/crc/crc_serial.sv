// crc_serial.sv
//
// The division by g(x) done one message bit after another, BITS of them in one
// combinational chain. It is written by hand from the shift register of "CRC
// Hardware" and uses no matrix, so it is the reference a generated step is
// proved equal to. Bit k on the wire is found in d, and the coefficient of x^i
// in s, by the same two rules the generated modules follow:
//
//     REFIN  = 0   the top bit of each unit comes first      REFIN  = 1   the low bit
//     REFOUT = 0   the coefficient of x^i sits in s[i]       REFOUT = 1   in s[R-1-i]
//
// It is BITS stages deep and only meant for simulation and proof.
//
// From "Project: Parallel CRC Generator" in Error Correction Coding.

module crc_serial #(
    parameter int           R      = 5,       // bits of the CRC
    parameter logic [R-1:0] POLY   = 5'h05,   // g(x) without its x^R term
    parameter int           BITS   = 4,       // message bits taken in one pass
    parameter int           UNIT   = 4,       // bits in one lane, 8 for bytes
    parameter bit           REFIN  = 0,
    parameter bit           REFOUT = 0
) (
    input  logic [R-1:0]    s,
    input  logic [BITS-1:0] d,
    output logic [R-1:0]    n
);

    logic [R-1:0] stage [BITS+1];             // the register, x^(R-1) first, after k bits

    for (genvar i = 0; i < R; i++) begin : g_ends
        assign stage[0][i] = REFOUT ? s[R-1-i] : s[i];
        assign n[i]        = REFOUT ? stage[BITS][R-1-i] : stage[BITS][i];
    end

    for (genvar k = 0; k < BITS; k++) begin : g_bit
        localparam int LANE = (k / UNIT) * UNIT;
        localparam int AT   = REFIN ? k : LANE + UNIT - 1 - (k - LANE);
        wire feedback = stage[k][R-1] ^ d[AT];
        assign stage[k+1] = {stage[k][R-2:0], 1'b0} ^ (feedback ? POLY : '0);
    end

endmodule
