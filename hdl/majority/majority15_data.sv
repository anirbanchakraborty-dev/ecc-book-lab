// majority15_data.sv
//
// The parallel majority-logic decoder of the (15,7) code with the seven data
// positions as its only outputs. In the systematic form of the code the check
// bits are at positions 0 to 7 and the data bits at positions 8 to 14, so
// synthesis removes the votes and the corrections of the eight check bits.
//
// From "Majority Logic and Finite-Geometry Codes" in Error Correction Coding.
// Needs vote4.sv and majority15_parallel.sv. Synthesizable.

module majority15_data (
    input  logic [14:0] word,    // received word, position i in bit i
    output logic [6:0]  data     // the corrected data bits, position i + 8 in bit i
);

    logic [14:0] fixed;

    majority15_parallel decoder (.word(word), .fixed(fixed));

    assign data = fixed[14:8];

endmodule
