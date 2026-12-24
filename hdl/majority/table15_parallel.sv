// table15_parallel.sv
//
// Parallel syndrome decoder of the same (15,7) code, for comparison. The word is
// divided by the generator polynomial x^8 + x^7 + x^6 + x^4 + 1, and the eight
// bits of the remainder are compared with the remainder of every pattern of one
// error and of two errors. Position i is inverted when the pattern that matches
// contains it. A remainder that matches no pattern changes nothing.
//
// The decoder is combinational and corrects every pattern of up to two errors.
//
// From "Majority Logic and Finite-Geometry Codes" in Error Correction Coding.
// Synthesizable.

module table15_parallel (
    input  logic [14:0] word,
    output logic [14:0] fixed
);

    // the remainder of x^i
    function automatic logic [7:0] column(input int i);
        logic [7:0] r;
        r = 8'h01;
        for (int k = 0; k < i; k++) r = {r[6:0], 1'b0} ^ (r[7] ? 8'hD1 : 8'h00);
        column = r;
    endfunction

    logic [7:0]  part [0:15];    // part[i] is the remainder of the first i positions
    logic [7:0]  syndrome;
    logic [14:0] flip;

    assign part[0] = 8'h00;
    for (genvar i = 0; i < 15; i++) begin : g_syndrome
        localparam logic [7:0] COLUMN = column(i);
        assign part[i + 1] = part[i] ^ (COLUMN & {8{word[i]}});
    end
    assign syndrome = part[15];

    for (genvar i = 0; i < 15; i++) begin : g_flip
        logic [14:0] match;      // match[j] is errors at i and j, match[i] is one error at i
        for (genvar j = 0; j < 15; j++) begin : g_pair
            localparam logic [7:0] PATTERN = (i == j) ? column(i) : (column(i) ^ column(j));
            assign match[j] = syndrome == PATTERN;
        end
        assign flip[i] = |match;
    end

    assign fixed = word ^ flip;

endmodule
