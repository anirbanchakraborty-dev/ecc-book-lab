// count_syndrome.sv
//
// The same task as gray_syndrome.sv with the patterns in counting order. The
// syndrome of the hard decision stays in its register, and the columns of all the
// places in the present pattern are added to it in every clock.
//
// From "Soft and Product Decoder Architecture" in Error Correction Coding.
// Synthesizable.

module count_syndrome #(
    parameter int P = 4,    // positions that are flipped
    parameter int M = 8     // bits of a syndrome
) (
    input  logic                clk,
    input  logic                start,
    input  logic [M-1:0]        syndrome_in,
    input  logic [P-1:0][M-1:0] column,
    output logic [P-1:0]        pattern,
    output logic [M-1:0]        syndrome,
    output logic                last
);
    logic [M-1:0] base;

    assign last = &pattern;

    always_comb begin
        syndrome = base;
        for (int j = 0; j < P; j++)
            syndrome = syndrome ^ (column[j] & {M{pattern[j]}});
    end

    always_ff @(posedge clk)
        if (start) begin
            pattern <= '0;
            base    <= syndrome_in;
        end else if (!last)
            pattern <= pattern + 1'b1;
endmodule
