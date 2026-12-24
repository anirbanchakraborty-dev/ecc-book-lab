// crc_step_formal.sv
//
// What is proved about one generated module, without a clock:
//
//   STEP  the step equals BITS turns of the shift register in crc_serial,
//         for every register s and every word d
//   TRIM  a trimming stage followed by its own number of zero bits through
//         crc_serial gives back what went in, for every register s
//
// The runner sets STEP_MODULE to the generated step, or DATA_MODULE and
// LOOP_MODULE to its two halves, or TRIM_MODULE to one trimming stage.
// UNITS restricts the inputs to zero and the vectors with a single 1. Both sides
// are sums of their inputs, so that already fixes them for every input, which is
// the theorem "One Bit at a Time" of the chapter.
//
// From "Project: Parallel CRC Generator" in Error Correction Coding.

module crc_step_formal #(
    parameter int           R      = 5,
    parameter logic [R-1:0] POLY   = 5'h05,
    parameter int           BITS   = 4,
    parameter int           UNIT   = 4,
    parameter bit           REFIN  = 0,
    parameter bit           REFOUT = 0,
    parameter bit           UNITS  = 0
) (
    input logic [R-1:0]    s,
    input logic [BITS-1:0] d
);

    logic [R-1:0] fast, slow;

`ifdef TRIM_MODULE
    // BITS zero bits through the shift register undo the stage.
    logic [R-1:0] trimmed;
    `TRIM_MODULE dut (.t(s), .u(trimmed));
    crc_serial #(.R(R), .POLY(POLY), .BITS(BITS), .UNIT(UNIT), .REFIN(REFIN), .REFOUT(REFOUT))
        zeros (.s(trimmed), .d('0), .n(fast));
    assign slow = s;
`else
`ifdef DATA_MODULE
    logic [R-1:0] q;
    `DATA_MODULE data_sums (.d(d), .q(q));
    `LOOP_MODULE loop (.s(s), .q(q), .n(fast));
`else
    `STEP_MODULE dut (.s(s), .d(d), .n(fast));
`endif
    crc_serial #(.R(R), .POLY(POLY), .BITS(BITS), .UNIT(UNIT), .REFIN(REFIN), .REFOUT(REFOUT))
        reference (.s(s), .d(d), .n(slow));
`endif

    wire [R+BITS-1:0] all = {s, d};

    always_comb begin
        if (UNITS) assume ((all & (all - 1'b1)) == '0);
        a_equal: assert (fast == slow);
`ifdef COVER
        c_input: cover (all[R+BITS-1] && fast != '0);
`endif
    end

endmodule
