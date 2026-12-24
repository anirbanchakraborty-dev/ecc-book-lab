// vote4.sv
//
// Majority element with four inputs. The output is 1 when more than two of the
// inputs are 1, so a tie of two against two gives 0.
//
// From "Majority Logic and Finite-Geometry Codes" in Error Correction Coding.
// Synthesizable.

module vote4 (
    input  logic [3:0] a,
    output logic       more
);

    // three or four ones: both of one pair together with at least one of the other
    assign more = (a[0] & a[1] & (a[2] | a[3])) | (a[2] & a[3] & (a[0] | a[1]));

endmodule
