// crc8_smbus_d16.sv
//
// CRC-8/SMBUS, two bytes a clock.
// Written by gen_crc.py. Change the generator and run it again, not this file.
//
//   width 8, polynomial 07, initial value 00,
//   refin false, refout false, final XOR 00, 16 bits a clock
//   44 XOR gates in the step, 5 levels of them in the loop
//
// From "Project: Parallel CRC Generator" in Error Correction Coding.

// One word of the division: n = (x^W S(x) + x^r M(x)) mod g(x).
// e0 is the first bit on the wire plus the register bit it meets.
module crc8_smbus_d16_step (
    input  logic [7:0] s,
    input  logic [15:0] d,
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
    wire p0 = d[14] ^ e3;
    wire p1 = e2 ^ e0;
    wire p2 = d[8] ^ p0;
    wire p3 = d[9] ^ d[10];
    wire p4 = d[11] ^ d[12];
    wire p5 = d[13] ^ e4;
    wire p6 = d[15] ^ e1;
    wire p7 = e7 ^ e5;
    wire p8 = e6 ^ p1;
    assign n[0] = p2 ^ (e7 ^ p6);
    assign n[1] = p8 ^ ((d[9] ^ e1) ^ p2);
    assign n[2] = (p3 ^ p1) ^ (p7 ^ p2);
    assign n[3] = (p3 ^ p6) ^ ((d[11] ^ e6) ^ (e4 ^ e2));
    assign n[4] = (p4 ^ p7) ^ ((d[10] ^ e3) ^ (e1 ^ e0));
    assign n[5] = p8 ^ (p4 ^ p5);
    assign n[6] = (e5 ^ e1) ^ ((d[12] ^ d[13]) ^ p0);
    assign n[7] = p5 ^ ((d[14] ^ d[15]) ^ p1);
endmodule

// Takes 8 zero bits back out: u = x^-8 T(x) mod g(x).
module crc8_smbus_d16_trim8 (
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

// The CRC appears 2 clocks after the last beat is taken, and the next message may start at once.
module crc8_smbus_d16 (
    input  logic       clk,
    input  logic       rst_n,
    input  logic       valid,      // a beat is present
    input  logic       last,       // it is the last beat of its message
    input  logic [0:0] empty,      // on the last beat, how many top lanes hold no message
    input  logic [15:0] data,      // byte 0, the first on the wire, in the lowest lane
    output logic       crc_valid,
    output logic [7:0] crc
);
    localparam logic [7:0] INIT   = 8'h00;
    localparam logic [7:0] XOROUT = 8'h00;

    logic [7:0] s, n;                // the register and its next value

    // The lanes past the end of the message read as zeros.
    logic [1:0] keep;
    logic [15:0] d;
    assign keep[0] = 1'b1;
    assign keep[1] = !(last && empty >= 1'd1);
    assign d[7:0] = data[7:0] & {8{keep[0]}};
    assign d[15:8] = data[15:8] & {8{keep[1]}};

    crc8_smbus_d16_step step (.s(s), .d(d), .n(n));

    // The register starts again as soon as a message ends.
    always_ff @(posedge clk) begin
        if (!rst_n)     s <= INIT;
        else if (valid) s <= last ? INIT : n;
    end

    // The finished register leaves the loop, and each stage takes some zeros back out.
    logic [7:0] t0;
    logic        v0;
    logic [0:0]  z0;
    always_ff @(posedge clk) begin
        v0 <= rst_n && valid && last;
        t0 <= n;
        z0 <= empty;
    end

    logic [7:0] u0, t1;
    logic        v1;
    crc8_smbus_d16_trim8 trim8 (.t(t0), .u(u0));
    always_ff @(posedge clk) begin
        v1 <= rst_n && v0;
        t1 <= z0[0] ? u0 : t0;
    end

    assign crc_valid = v1;
    assign crc       = t1 ^ XOROUT;
endmodule
