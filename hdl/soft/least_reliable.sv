// least_reliable.sv
//
// Keeps the P least reliable positions of a word that arrives one position per
// clock. Cell 0 holds the smallest reliability so far, cell 1 the next, and so
// on. The new value is compared with every cell at once. A cell that is empty or
// holds a larger value makes room: it takes the new value when the cell before it
// stays, and the content of the cell before it otherwise. Between equal values
// the earlier position stays in front.
//
// start is given together with the first value of a word and empties the cells.
//
// From "Soft and Product Decoder Architecture" in Error Correction Coding.
// Synthesizable.

module least_reliable #(
    parameter int P  = 4,   // cells
    parameter int RW = 4,   // bits of a reliability
    parameter int IW = 4    // bits of a position
) (
    input  logic                 clk,
    input  logic                 start,
    input  logic [RW-1:0]        reliability,
    input  logic [IW-1:0]        position,
    output logic [P-1:0]         full,
    output logic [P-1:0][RW-1:0] held_r,
    output logic [P-1:0][IW-1:0] held_i
);
    logic [P-1:0] room;   // cell j is empty or holds a larger value

    always_comb
        for (int j = 0; j < P; j++)
            room[j] = start || !full[j] || (reliability < held_r[j]);

    always_ff @(posedge clk)
        for (int j = 0; j < P; j++)
            if (room[j]) begin
                if (j == 0 || !room[(j + P - 1) % P]) begin
                    full[j]   <= 1'b1;
                    held_r[j] <= reliability;
                    held_i[j] <= position;
                end else begin
                    full[j]   <= full[(j + P - 1) % P] && !start;
                    held_r[j] <= held_r[(j + P - 1) % P];
                    held_i[j] <= held_i[(j + P - 1) % P];
                end
            end
endmodule
