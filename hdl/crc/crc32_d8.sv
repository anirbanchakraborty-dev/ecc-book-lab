// crc32_d8.sv
//
// CRC-32, one byte a clock.
// Written by gen_crc.py. Change the generator and run it again, not this file.
//
//   width 32, polynomial 04C11DB7, initial value FFFFFFFF,
//   refin true, refout true, final XOR FFFFFFFF, 8 bits a clock
//   71 XOR gates in the step, 5 levels of them in the loop
//
// From "Project: Parallel CRC Generator" in Error Correction Coding.

// One word of the division: n = (x^W S(x) + x^r M(x)) mod g(x).
// e0 is the first bit on the wire plus the register bit it meets.
module crc32_d8_step (
    input  logic [31:0] s,
    input  logic [7:0] d,
    output logic [31:0] n
);
    wire e0 = d[0] ^ s[0];
    wire e1 = d[1] ^ s[1];
    wire e2 = d[2] ^ s[2];
    wire e3 = d[3] ^ s[3];
    wire e4 = d[4] ^ s[4];
    wire e5 = d[5] ^ s[5];
    wire e6 = d[6] ^ s[6];
    wire e7 = d[7] ^ s[7];
    wire p0 = e7 ^ e1;
    wire p1 = e6 ^ e0;
    wire p2 = e5 ^ e4;
    wire p3 = e3 ^ e2;
    wire p4 = e5 ^ e1;
    wire p5 = e4 ^ e3;
    wire p6 = e4 ^ e0;
    wire p7 = e2 ^ p2;
    wire p8 = p0 ^ p1;
    wire p9 = e7 ^ e6;
    wire p10 = e7 ^ p7;
    wire p11 = e6 ^ e5;
    wire p12 = e3 ^ e0;
    wire p13 = p1 ^ p3;
    wire p14 = p3 ^ p11;
    wire p15 = p5 ^ p9;
    assign n[0] = s[8] ^ e2;
    assign n[1] = s[9] ^ p12;
    assign n[2] = p6 ^ (s[10] ^ e1);
    assign n[3] = p4 ^ (s[11] ^ e2);
    assign n[4] = s[12] ^ p13;
    assign n[5] = p5 ^ (s[13] ^ p0);
    assign n[6] = s[14] ^ p2;
    assign n[7] = p1 ^ (s[15] ^ e5);
    assign n[8] = p0 ^ (s[16] ^ e6);
    assign n[9] = s[17] ^ e7;
    assign n[10] = s[18] ^ e2;
    assign n[11] = s[19] ^ e3;
    assign n[12] = s[20] ^ p6;
    assign n[13] = p4 ^ (s[21] ^ e0);
    assign n[14] = (s[22] ^ e6) ^ (e2 ^ e1);
    assign n[15] = p3 ^ (s[23] ^ e7);
    assign n[16] = p6 ^ (s[24] ^ p3);
    assign n[17] = (s[25] ^ e1) ^ (p2 ^ p12);
    assign n[18] = p7 ^ (p1 ^ (s[26] ^ e1));
    assign n[19] = p14 ^ (s[27] ^ p0);
    assign n[20] = s[28] ^ p15;
    assign n[21] = s[29] ^ p10;
    assign n[22] = s[30] ^ p14;
    assign n[23] = s[31] ^ p15;
    assign n[24] = e0 ^ p10;
    assign n[25] = p4 ^ p13;
    assign n[26] = p8 ^ (e4 ^ p3);
    assign n[27] = p2 ^ (e3 ^ p0);
    assign n[28] = p1 ^ p2;
    assign n[29] = e5 ^ p8;
    assign n[30] = p8;
    assign n[31] = p0;
endmodule

// The CRC appears 1 clock after the last beat is taken, and the next message may start at once.
module crc32_d8 (
    input  logic       clk,
    input  logic       rst_n,
    input  logic       valid,      // a beat is present
    input  logic       last,       // it is the last beat of its message
    /* verilator lint_off UNUSEDSIGNAL */
    input  logic [0:0] empty,      // unused, every beat is full
    /* verilator lint_on UNUSEDSIGNAL */
    input  logic [7:0] data,      // byte 0, the first on the wire, in the lowest lane
    output logic       crc_valid,
    output logic [31:0] crc
);
    localparam logic [31:0] INIT   = 32'hFFFFFFFF;
    localparam logic [31:0] XOROUT = 32'hFFFFFFFF;

    logic [31:0] s, n;                // the register and its next value
    wire  [7:0] d = data;

    crc32_d8_step step (.s(s), .d(d), .n(n));

    // The register starts again as soon as a message ends.
    always_ff @(posedge clk) begin
        if (!rst_n)     s <= INIT;
        else if (valid) s <= last ? INIT : n;
    end

    // The finished register leaves the loop.
    logic [31:0] t0;
    logic        v0;
    always_ff @(posedge clk) begin
        v0 <= rst_n && valid && last;
        t0 <= n;
    end

    assign crc_valid = v0;
    assign crc       = t0 ^ XOROUT;
endmodule
