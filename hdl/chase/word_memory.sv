// word_memory.sv
//
// Two banks of 32 entries, one entry per position of a word, addressed by the
// bank and the label of the position. One entry is written per clock. Each of
// the READS read ports answers in the same clock.
//
// From "Project: A Chase Decoder" in Error Correction Coding.
// Synthesizable. No reset: every entry is written before it is read.

module word_memory #(
    parameter int WIDTH = 4,
    parameter int READS = 2
) (
    input  logic                        clk,
    input  logic                        write,
    input  logic [5:0]                  write_at,    // {bank, label}
    input  logic [WIDTH-1:0]            write_data,
    input  logic [READS-1:0][5:0]       read_at,
    output logic [READS-1:0][WIDTH-1:0] read_data
);
    logic [WIDTH-1:0] entry [64];

    always_ff @(posedge clk)
        if (write) entry[write_at] <= write_data;

    always_comb
        for (int k = 0; k < READS; k++)
            read_data[k] = entry[read_at[k]];
endmodule
