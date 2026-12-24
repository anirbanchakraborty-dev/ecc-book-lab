// crc5_token_d4.sv
//
// The CRC of the worked example, four bits a clock.
// Written by gen_crc.py. Change the generator and run it again, not this file.
//
//   width 5, polynomial 05, initial value 00,
//   refin false, refout false, final XOR 00, 4 bits a clock
//   8 XOR gates in the step, 3 levels of them in the loop
//
// From "Project: Parallel CRC Generator" in Error Correction Coding.

// One word of the division: n = (x^W S(x) + x^r M(x)) mod g(x).
// e0 is the first bit on the wire plus the register bit it meets.
module crc5_token_d4_step (
    input  logic [4:0] s,
    input  logic [3:0] d,
    output logic [4:0] n
);
    wire e0 = d[3] ^ s[4];
    wire e1 = d[2] ^ s[3];
    wire e2 = d[1] ^ s[2];
    wire e3 = d[0] ^ s[1];
    wire p0 = e3 ^ e0;
    assign n[0] = p0;
    assign n[1] = e2;
    assign n[2] = e1 ^ p0;
    assign n[3] = e2 ^ e0;
    assign n[4] = s[0] ^ e1;
endmodule

// The CRC appears 1 clock after the last beat is taken, and the next message may start at once.
module crc5_token_d4 (
    input  logic       clk,
    input  logic       rst_n,
    input  logic       valid,      // a beat is present
    input  logic       last,       // it is the last beat of its message
    /* verilator lint_off UNUSEDSIGNAL */
    input  logic [0:0] empty,      // unused, every beat is full
    /* verilator lint_on UNUSEDSIGNAL */
    input  logic [3:0] data,      // byte 0, the first on the wire, in the lowest lane
    output logic       crc_valid,
    output logic [4:0] crc
);
    localparam logic [4:0] INIT   = 5'h00;
    localparam logic [4:0] XOROUT = 5'h00;

    logic [4:0] s, n;                // the register and its next value
    wire  [3:0] d = data;

    crc5_token_d4_step step (.s(s), .d(d), .n(n));

    // The register starts again as soon as a message ends.
    always_ff @(posedge clk) begin
        if (!rst_n)     s <= INIT;
        else if (valid) s <= last ? INIT : n;
    end

    // The finished register leaves the loop.
    logic [4:0] t0;
    logic        v0;
    always_ff @(posedge clk) begin
        v0 <= rst_n && valid && last;
        t0 <= n;
    end

    assign crc_valid = v0;
    assign crc       = t0 ^ XOROUT;
endmodule
