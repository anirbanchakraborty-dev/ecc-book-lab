// locator_sequence.sv
//
// Gives each clock of a 32-clock word the label of its position. A label is an
// element of GF(32), written on the basis 1, a, a^2, a^3, a^4 with
// a^5 = a^2 + 1. The positions come in the order
//
//     a^30, a^29, ..., a, 1, 0
//
// so that the coefficient of the highest power is first and the overall parity
// bit, whose label is 0, is last. One step divides by a, which is a shift to
// the right with two XORs. The only exception is the step from 1 to 0.
//
// `first` marks the first clock of a word. `active` is high in all 32 clocks and
// `last` in the 32nd. After the word the label register runs on without harm,
// because `active` is low and the next `first` overrides it.
//
// From "Project: A Chase Decoder" in Error Correction Coding.
// Synthesizable.

module locator_sequence (
    input  logic       clk,
    input  logic       rst,        // synchronous
    input  logic       first,
    output logic       active,
    output logic       last,
    output logic [4:0] x
);
    localparam logic [4:0] TOP = 5'b10010;    // a^30 = a^4 + a, the inverse of a

    logic       running;
    logic [4:0] held;

    assign active = first || running;
    assign last   = running && !first && (held == '0);
    assign x      = first ? TOP : held;

    always_ff @(posedge clk) begin
        if (rst) running <= 1'b0;
        else     running <= active && !last;
        if (x == 5'd1) held <= '0;
        else           held <= {1'b0, x[4:1]} ^ (x[0] ? TOP : 5'd0);
    end
endmodule
