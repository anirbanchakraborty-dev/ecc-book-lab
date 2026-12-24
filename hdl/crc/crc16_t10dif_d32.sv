// crc16_t10dif_d32.sv
//
// CRC-16/T10-DIF, four bytes a clock.
// Written by gen_crc.py. Change the generator and run it again, not this file.
//
//   width 16, polynomial 8BB7, initial value 0000,
//   refin false, refout false, final XOR 0000, 32 bits a clock
//   142 XOR gates in the step, 7 levels of them in the loop
//
// From "Project: Parallel CRC Generator" in Error Correction Coding.

// One word of the division: n = (x^W S(x) + x^r M(x)) mod g(x).
// e0 is the first bit on the wire plus the register bit it meets.
module crc16_t10dif_d32_step (
    input  logic [15:0] s,
    input  logic [31:0] d,
    output logic [15:0] n
);
    wire e0 = d[7] ^ s[15];
    wire e1 = d[6] ^ s[14];
    wire e2 = d[5] ^ s[13];
    wire e3 = d[4] ^ s[12];
    wire e4 = d[3] ^ s[11];
    wire e5 = d[2] ^ s[10];
    wire e6 = d[1] ^ s[9];
    wire e7 = d[0] ^ s[8];
    wire e8 = d[15] ^ s[7];
    wire e9 = d[14] ^ s[6];
    wire e10 = d[13] ^ s[5];
    wire e11 = d[12] ^ s[4];
    wire e12 = d[11] ^ s[3];
    wire e13 = d[10] ^ s[2];
    wire e14 = d[9] ^ s[1];
    wire e15 = d[8] ^ s[0];
    wire p0 = d[27] ^ e4;
    wire p1 = d[25] ^ e6;
    wire p2 = d[18] ^ d[19];
    wire p3 = d[24] ^ d[23];
    wire p4 = d[28] ^ e14;
    wire p5 = d[16] ^ e15;
    wire p6 = d[20] ^ e13;
    wire p7 = e9 ^ p0;
    wire p8 = e12 ^ e3;
    wire p9 = d[26] ^ e5;
    wire p10 = d[29] ^ p1;
    wire p11 = d[30] ^ d[22];
    wire p12 = d[31] ^ e7;
    wire p13 = e11 ^ p6;
    wire p14 = p4 ^ p8;
    wire p15 = d[21] ^ p3;
    wire p16 = e10 ^ p2;
    wire p17 = e8 ^ p7;
    wire p18 = d[24] ^ d[17];
    wire p19 = d[17] ^ p5;
    wire p20 = d[18] ^ p13;
    wire p21 = e3 ^ p12;
    wire p22 = e2 ^ p9;
    wire p23 = e1 ^ p10;
    wire p24 = e0 ^ p15;
    wire p25 = d[27] ^ p11;
    wire p26 = d[29] ^ e12;
    wire p27 = d[30] ^ p17;
    wire p28 = d[31] ^ d[23];
    wire p29 = d[17] ^ e15;
    wire p30 = d[19] ^ d[20];
    wire p31 = d[21] ^ p14;
    wire p32 = e14 ^ p10;
    wire p33 = e13 ^ p0;
    wire p34 = e9 ^ p3;
    wire p35 = e7 ^ p18;
    wire p36 = e6 ^ p22;
    wire p37 = e2 ^ p2;
    wire p38 = e1 ^ p1;
    wire p39 = e0 ^ p16;
    wire p40 = p5 ^ p11;
    wire p41 = p6 ^ p28;
    wire p42 = p21 ^ p27;
    assign n[0] = p42 ^ ((p15 ^ p22) ^ ((d[28] ^ p1) ^ p20));
    assign n[1] = (p13 ^ p40) ^ ((e1 ^ p16) ^ (p26 ^ p34));
    assign n[2] = (p39 ^ (e15 ^ p35)) ^ (p36 ^ (p14 ^ p33));
    assign n[3] = (p14 ^ (e5 ^ p37)) ^ (p23 ^ (p7 ^ p13));
    assign n[4] = ((d[27] ^ e12) ^ p39) ^ ((p12 ^ p34) ^ p23);
    assign n[5] = (p21 ^ p24) ^ (p33 ^ (p5 ^ p37));
    assign n[6] = (p14 ^ p19) ^ (p38 ^ (p30 ^ (d[22] ^ e2)));
    assign n[7] = ((p4 ^ (e0 ^ p18)) ^ p23) ^ p42;
    assign n[8] = ((d[29] ^ d[16]) ^ (d[20] ^ e11)) ^ (p7 ^ p24);
    assign n[9] = ((p29 ^ (d[22] ^ e10)) ^ p20) ^ (p36 ^ (p7 ^ (p3 ^ p12)));
    assign n[10] = ((p5 ^ p16) ^ p17) ^ (p31 ^ ((d[23] ^ e5) ^ p38));
    assign n[11] = ((d[31] ^ p2) ^ p24) ^ ((p25 ^ p29) ^ p32);
    assign n[12] = ((d[25] ^ p2) ^ p40) ^ (p41 ^ (p4 ^ p9));
    assign n[13] = (p19 ^ p41) ^ (((d[26] ^ d[19]) ^ p0) ^ (p26 ^ (d[21] ^ e14)));
    assign n[14] = (p25 ^ p19) ^ (p20 ^ p31);
    assign n[15] = ((p9 ^ p35) ^ p17) ^ (p32 ^ ((e10 ^ p11) ^ (p30 ^ p8)));
endmodule

// Takes 8 zero bits back out: u = x^-8 T(x) mod g(x).
module crc16_t10dif_d32_trim8 (
    input  logic [15:0] t,
    output logic [15:0] u
);
    wire p0 = t[1] ^ t[2];
    wire p1 = t[0] ^ p0;
    wire p2 = t[5] ^ t[7];
    wire p3 = t[4] ^ t[6];
    wire p4 = t[3] ^ p1;
    wire p5 = t[1] ^ t[6];
    wire p6 = t[2] ^ p2;
    wire p7 = t[3] ^ p0;
    wire p8 = t[5] ^ p4;
    wire p9 = t[7] ^ p3;
    wire p10 = p2 ^ p4;
    assign u[0] = (t[1] ^ t[3]) ^ (t[8] ^ p2);
    assign u[1] = (t[9] ^ p2) ^ (p3 ^ p7);
    assign u[2] = p1 ^ (t[10] ^ p3);
    assign u[3] = t[11] ^ p10;
    assign u[4] = p6 ^ (t[12] ^ p3);
    assign u[5] = p5 ^ (t[0] ^ t[13]);
    assign u[6] = (t[7] ^ t[14]) ^ p1;
    assign u[7] = t[15] ^ p6;
    assign u[8] = p2 ^ p5;
    assign u[9] = t[6] ^ p8;
    assign u[10] = p7 ^ p9;
    assign u[11] = t[4] ^ p1;
    assign u[12] = p8;
    assign u[13] = p3 ^ p4;
    assign u[14] = t[4] ^ p10;
    assign u[15] = (t[0] ^ t[2]) ^ p9;
endmodule

// Takes 16 zero bits back out: u = x^-16 T(x) mod g(x).
module crc16_t10dif_d32_trim16 (
    input  logic [15:0] t,
    output logic [15:0] u
);
    wire p0 = t[2] ^ t[9];
    wire p1 = t[3] ^ t[10];
    wire p2 = t[7] ^ p0;
    wire p3 = t[8] ^ p1;
    wire p4 = t[4] ^ t[15];
    wire p5 = t[6] ^ t[11];
    wire p6 = t[1] ^ p2;
    wire p7 = t[5] ^ t[12];
    wire p8 = t[13] ^ p4;
    wire p9 = t[0] ^ p5;
    wire p10 = t[14] ^ p3;
    wire p11 = t[5] ^ t[13];
    wire p12 = p6 ^ p7;
    wire p13 = t[0] ^ t[6];
    wire p14 = t[2] ^ t[15];
    wire p15 = t[3] ^ t[14];
    wire p16 = t[7] ^ t[14];
    wire p17 = t[9] ^ p4;
    wire p18 = t[10] ^ p13;
    wire p19 = t[12] ^ p9;
    wire p20 = p0 ^ p5;
    wire p21 = p1 ^ p7;
    wire p22 = p3 ^ p8;
    assign u[0] = p8 ^ p20;
    assign u[1] = (p8 ^ p9) ^ (p21 ^ (t[14] ^ p2));
    assign u[2] = p10 ^ p12;
    assign u[3] = p20 ^ p22;
    assign u[4] = (p14 ^ p16) ^ ((t[6] ^ t[13]) ^ p21);
    assign u[5] = p2 ^ (t[8] ^ p15);
    assign u[6] = p3 ^ p17;
    assign u[7] = p18 ^ (p11 ^ p14);
    assign u[8] = p6 ^ (p15 ^ p8);
    assign u[9] = p10 ^ (p11 ^ (t[9] ^ p5));
    assign u[10] = p19 ^ (p17 ^ (t[10] ^ p16));
    assign u[11] = ((t[4] ^ t[8]) ^ p18) ^ p12;
    assign u[12] = (p11 ^ p3) ^ (p9 ^ p6);
    assign u[13] = (t[4] ^ p6) ^ (p10 ^ p19);
    assign u[14] = p12 ^ ((t[0] ^ t[11]) ^ p22);
    assign u[15] = (p7 ^ (t[1] ^ t[15])) ^ p10;
endmodule

// The CRC appears 3 clocks after the last beat is taken, and the next message may start at once.
module crc16_t10dif_d32 (
    input  logic       clk,
    input  logic       rst_n,
    input  logic       valid,      // a beat is present
    input  logic       last,       // it is the last beat of its message
    input  logic [1:0] empty,      // on the last beat, how many top lanes hold no message
    input  logic [31:0] data,      // byte 0, the first on the wire, in the lowest lane
    output logic       crc_valid,
    output logic [15:0] crc
);
    localparam logic [15:0] INIT   = 16'h0000;
    localparam logic [15:0] XOROUT = 16'h0000;

    logic [15:0] s, n;                // the register and its next value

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

    crc16_t10dif_d32_step step (.s(s), .d(d), .n(n));

    // The register starts again as soon as a message ends.
    always_ff @(posedge clk) begin
        if (!rst_n)     s <= INIT;
        else if (valid) s <= last ? INIT : n;
    end

    // The finished register leaves the loop, and each stage takes some zeros back out.
    logic [15:0] t0;
    logic        v0;
    logic [1:0]  z0;
    always_ff @(posedge clk) begin
        v0 <= rst_n && valid && last;
        t0 <= n;
        z0 <= empty;
    end

    logic [15:0] u0, t1;
    logic        v1;
    logic [1:1]  z1;
    crc16_t10dif_d32_trim8 trim8 (.t(t0), .u(u0));
    always_ff @(posedge clk) begin
        v1 <= rst_n && v0;
        t1 <= z0[0] ? u0 : t0;
        z1 <= z0[1:1];
    end

    logic [15:0] u1, t2;
    logic        v2;
    crc16_t10dif_d32_trim16 trim16 (.t(t1), .u(u1));
    always_ff @(posedge clk) begin
        v2 <= rst_n && v1;
        t2 <= z1[1] ? u1 : t1;
    end

    assign crc_valid = v2;
    assign crc       = t2 ^ XOROUT;
endmodule
