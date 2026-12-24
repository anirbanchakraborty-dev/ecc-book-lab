// gray_syndrome.sv
//
// Steps through the 2^P test patterns of a Chase decoder in Gray order and keeps
// the syndrome of the word with the present pattern flipped. One place of the
// pattern changes per clock, so the syndrome changes by one column of the
// parity-check matrix.
//
// start loads the syndrome of the hard decision, which belongs to the empty
// pattern. column[j] is the parity-check column of the j-th least reliable
// position. The last pattern is kept until the next start. At the last count no
// place is flipped, the change is zero, and the syndrome holds without an enable.
//
// From "Soft and Product Decoder Architecture" in Error Correction Coding.
// Synthesizable.

module gray_syndrome #(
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
    logic [P-1:0] count, flip;
    logic [M-1:0] change;

    assign last    = &count;
    assign pattern = count ^ (count >> 1);
    assign flip    = ~count & (count + 1'b1);   // the lowest 0 of the count

    always_comb begin
        change = '0;
        for (int j = 0; j < P; j++)
            change = change ^ (column[j] & {M{flip[j]}});
    end

    always_ff @(posedge clk) begin
        syndrome <= start ? syndrome_in : syndrome ^ change;
        if (start)
            count <= '0;
        else if (!last)
            count <= count + 1'b1;
    end
endmodule
