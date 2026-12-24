// crc8_smbus_d32.sv
//
// CRC-8/SMBUS, four bytes a clock.
// Written by gen_crc.py. Change the generator and run it again, not this file.
//
//   width 8, polynomial 07, initial value 00,
//   refin false, refout false, final XOR 00, 32 bits a clock
//   79 XOR gates in the step, 6 levels of them in the loop
//
// From "Project: Parallel CRC Generator" in Error Correction Coding.

// One word of the division: n = (x^W S(x) + x^r M(x)) mod g(x).
// e0 is the first bit on the wire plus the register bit it meets.
module crc8_smbus_d32_step (
    input  logic [7:0] s,
    input  logic [31:0] d,
    output logic [7:0] n
);
    wire e0 = d[7] ^ s[7];
    wire e1 = d[6] ^ s[6];
    wire e2 = d[5] ^ s[5];
    wire e3 = d[4] ^ s[4];
    wire e4 = d[3] ^ s[3];
    wire e5 = d[2] ^ s[2];
    wire e6 = d[1] ^ s[1];
    wire e7 = d[0] ^ s[0];
    wire p0 = d[30] ^ d[20];
    wire p1 = d[21] ^ d[23];
    wire p2 = d[22] ^ d[8];
    wire p3 = d[9] ^ e2;
    wire p4 = d[10] ^ e1;
    wire p5 = e3 ^ p0;
    wire p6 = d[24] ^ p5;
    wire p7 = d[31] ^ p4;
    wire p8 = d[12] ^ p1;
    wire p9 = d[13] ^ p2;
    wire p10 = d[14] ^ p3;
    wire p11 = d[25] ^ d[26];
    wire p12 = d[27] ^ d[28];
    wire p13 = d[29] ^ d[19];
    wire p14 = d[16] ^ d[18];
    wire p15 = d[17] ^ d[15];
    wire p16 = d[11] ^ e5;
    wire p17 = e7 ^ p6;
    wire p18 = e6 ^ p11;
    wire p19 = e4 ^ e0;
    wire p20 = p8 ^ p10;
    wire p21 = p12 ^ p19;
    assign n[0] = ((d[15] ^ e0) ^ p6) ^ (p7 ^ ((d[16] ^ d[11]) ^ p9));
    assign n[1] = ((d[25] ^ p15) ^ (p4 ^ p9)) ^ (p17 ^ p20);
    assign n[2] = p17 ^ (p10 ^ (p18 ^ (p1 ^ p14)));
    assign n[3] = ((e2 ^ p2) ^ (p15 ^ (d[27] ^ d[19]))) ^ (p7 ^ (p18 ^ (d[21] ^ e5)));
    assign n[4] = ((e1 ^ p14) ^ ((d[26] ^ d[20]) ^ (d[22] ^ d[23]))) ^ (p21 ^ (p16 ^ (d[9] ^ e7)));
    assign n[5] = ((d[10] ^ e6) ^ (e3 ^ p13)) ^ (p21 ^ ((d[17] ^ d[8]) ^ p8));
    assign n[6] = (p9 ^ p16) ^ ((d[18] ^ (d[28] ^ d[29])) ^ (p3 ^ p5));
    assign n[7] = p20 ^ (p7 ^ (p13 ^ (d[30] ^ e4)));
endmodule

// Takes 8 zero bits back out: u = x^-8 T(x) mod g(x).
module crc8_smbus_d32_trim8 (
    input  logic [7:0] t,
    output logic [7:0] u
);
    wire p0 = t[0] ^ t[3];
    wire p1 = t[1] ^ t[4];
    wire p2 = t[2] ^ t[5];
    wire p3 = t[6] ^ t[7];
    wire p4 = p0 ^ p1;
    wire p5 = p1 ^ p2;
    assign u[0] = (t[0] ^ t[7]) ^ p5;
    assign u[1] = p3 ^ (t[3] ^ t[4]);
    assign u[2] = t[1] ^ t[2];
    assign u[3] = t[2] ^ p0;
    assign u[4] = p4;
    assign u[5] = p5;
    assign u[6] = p2 ^ (t[6] ^ p0);
    assign u[7] = p3 ^ p4;
endmodule

// Takes 16 zero bits back out: u = x^-16 T(x) mod g(x).
module crc8_smbus_d32_trim16 (
    input  logic [7:0] t,
    output logic [7:0] u
);
    wire p0 = t[1] ^ t[7];
    wire p1 = t[0] ^ t[6];
    wire p2 = t[2] ^ t[3];
    wire p3 = t[4] ^ t[5];
    wire p4 = p0 ^ p1;
    wire p5 = t[4] ^ p0;
    wire p6 = p2 ^ p5;
    assign u[0] = t[0] ^ p6;
    assign u[1] = t[5] ^ t[7];
    assign u[2] = t[6] ^ p6;
    assign u[3] = p3 ^ (t[7] ^ p2);
    assign u[4] = p3 ^ (t[3] ^ p1);
    assign u[5] = p3 ^ p4;
    assign u[6] = (t[2] ^ t[5]) ^ p4;
    assign u[7] = p2 ^ p4;
endmodule

// The CRC appears 3 clocks after the last beat is taken, and the next message may start at once.
module crc8_smbus_d32 (
    input  logic       clk,
    input  logic       rst_n,
    input  logic       valid,      // a beat is present
    input  logic       last,       // it is the last beat of its message
    input  logic [1:0] empty,      // on the last beat, how many top lanes hold no message
    input  logic [31:0] data,      // byte 0, the first on the wire, in the lowest lane
    output logic       crc_valid,
    output logic [7:0] crc
);
    localparam logic [7:0] INIT   = 8'h00;
    localparam logic [7:0] XOROUT = 8'h00;

    logic [7:0] s, n;                // the register and its next value

    // The lanes past the end of the message read as zeros.
    logic [3:0] keep;
    logic [31:0] d;
    assign keep[0] = 1'b1;
    assign keep[1] = !(last && empty >= 2'd3);
    assign keep[2] = !(last && empty >= 2'd2);
    assign keep[3] = !(last && empty >= 2'd1);
    assign d[7:0] = data[7:0] & {8{keep[0]}};
    assign d[15:8] = data[15:8] & {8{keep[1]}};
    assign d[23:16] = data[23:16] & {8{keep[2]}};
    assign d[31:24] = data[31:24] & {8{keep[3]}};

    crc8_smbus_d32_step step (.s(s), .d(d), .n(n));

    // The register starts again as soon as a message ends.
    always_ff @(posedge clk) begin
        if (!rst_n)     s <= INIT;
        else if (valid) s <= last ? INIT : n;
    end

    // The finished register leaves the loop, and each stage takes some zeros back out.
    logic [7:0] t0;
    logic        v0;
    logic [1:0]  z0;
    always_ff @(posedge clk) begin
        v0 <= rst_n && valid && last;
        t0 <= n;
        z0 <= empty;
    end

    logic [7:0] u0, t1;
    logic        v1;
    logic [1:1]  z1;
    crc8_smbus_d32_trim8 trim8 (.t(t0), .u(u0));
    always_ff @(posedge clk) begin
        v1 <= rst_n && v0;
        t1 <= z0[0] ? u0 : t0;
        z1 <= z0[1:1];
    end

    logic [7:0] u1, t2;
    logic        v2;
    crc8_smbus_d32_trim16 trim16 (.t(t1), .u(u1));
    always_ff @(posedge clk) begin
        v2 <= rst_n && v1;
        t2 <= z1[1] ? u1 : t1;
    end

    assign crc_valid = v2;
    assign crc       = t2 ^ XOROUT;
endmodule
