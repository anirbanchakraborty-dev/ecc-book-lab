// crc32c_d64.sv
//
// CRC-32C, eight bytes a clock.
// Written by gen_crc.py. Change the generator and run it again, not this file.
//
//   width 32, polynomial 1EDC6F41, initial value FFFFFFFF,
//   refin true, refout true, final XOR FFFFFFFF, 64 bits a clock
//   454 XOR gates in the step, 7 levels of them in the loop
//
// From "Project: Parallel CRC Generator" in Error Correction Coding.

// One word of the division: n = (x^W S(x) + x^r M(x)) mod g(x).
// e0 is the first bit on the wire plus the register bit it meets.
module crc32c_d64_step (
    input  logic [31:0] s,
    input  logic [63:0] d,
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
    wire e8 = d[8] ^ s[8];
    wire e9 = d[9] ^ s[9];
    wire e10 = d[10] ^ s[10];
    wire e11 = d[11] ^ s[11];
    wire e12 = d[12] ^ s[12];
    wire e13 = d[13] ^ s[13];
    wire e14 = d[14] ^ s[14];
    wire e15 = d[15] ^ s[15];
    wire e16 = d[16] ^ s[16];
    wire e17 = d[17] ^ s[17];
    wire e18 = d[18] ^ s[18];
    wire e19 = d[19] ^ s[19];
    wire e20 = d[20] ^ s[20];
    wire e21 = d[21] ^ s[21];
    wire e22 = d[22] ^ s[22];
    wire e23 = d[23] ^ s[23];
    wire e24 = d[24] ^ s[24];
    wire e25 = d[25] ^ s[25];
    wire e26 = d[26] ^ s[26];
    wire e27 = d[27] ^ s[27];
    wire e28 = d[28] ^ s[28];
    wire e29 = d[29] ^ s[29];
    wire e30 = d[30] ^ s[30];
    wire e31 = d[31] ^ s[31];
    wire p0 = d[55] ^ d[38];
    wire p1 = e18 ^ e14;
    wire p2 = d[57] ^ d[34];
    wire p3 = d[52] ^ d[33];
    wire p4 = d[47] ^ e11;
    wire p5 = e30 ^ e12;
    wire p6 = d[62] ^ e15;
    wire p7 = d[60] ^ e13;
    wire p8 = d[59] ^ e1;
    wire p9 = d[58] ^ d[42];
    wire p10 = d[54] ^ d[53];
    wire p11 = d[51] ^ d[32];
    wire p12 = d[50] ^ e31;
    wire p13 = d[48] ^ e29;
    wire p14 = d[45] ^ d[36];
    wire p15 = d[61] ^ p1;
    wire p16 = d[49] ^ d[40];
    wire p17 = d[46] ^ d[37];
    wire p18 = d[44] ^ e25;
    wire p19 = d[43] ^ e24;
    wire p20 = e28 ^ e16;
    wire p21 = d[63] ^ e4;
    wire p22 = d[41] ^ e27;
    wire p23 = d[35] ^ e22;
    wire p24 = e0 ^ p4;
    wire p25 = d[39] ^ e6;
    wire p26 = e26 ^ p14;
    wire p27 = e21 ^ e10;
    wire p28 = d[56] ^ e17;
    wire p29 = e23 ^ e7;
    wire p30 = e5 ^ p20;
    wire p31 = e3 ^ p9;
    wire p32 = e2 ^ p7;
    wire p33 = p0 ^ p2;
    wire p34 = p5 ^ p19;
    wire p35 = e20 ^ e19;
    wire p36 = e9 ^ p18;
    wire p37 = p3 ^ p10;
    wire p38 = p17 ^ p22;
    wire p39 = d[41] ^ p8;
    wire p40 = e0 ^ p6;
    wire p41 = d[55] ^ p26;
    wire p42 = d[38] ^ p24;
    wire p43 = e15 ^ p11;
    wire p44 = e13 ^ p37;
    wire p45 = e8 ^ p12;
    wire p46 = p13 ^ p15;
    wire p47 = p16 ^ p33;
    wire p48 = p23 ^ p25;
    wire p49 = d[61] ^ p32;
    wire p50 = d[58] ^ p13;
    wire p51 = d[56] ^ p21;
    wire p52 = d[53] ^ e23;
    wire p53 = d[35] ^ e18;
    wire p54 = e26 ^ e8;
    wire p55 = e21 ^ p35;
    wire p56 = e14 ^ p45;
    wire p57 = p6 ^ p27;
    wire p58 = p12 ^ p30;
    wire p59 = d[63] ^ e17;
    wire p60 = d[63] ^ p39;
    wire p61 = d[60] ^ p42;
    wire p62 = d[57] ^ d[54];
    wire p63 = d[56] ^ p15;
    wire p64 = d[49] ^ p3;
    wire p65 = d[47] ^ d[33];
    wire p66 = d[46] ^ e25;
    wire p67 = d[45] ^ p0;
    wire p68 = d[39] ^ d[36];
    wire p69 = d[37] ^ p29;
    wire p70 = d[34] ^ p1;
    wire p71 = d[32] ^ p34;
    wire p72 = e31 ^ p18;
    wire p73 = e29 ^ p52;
    wire p74 = e27 ^ e9;
    wire p75 = e24 ^ p48;
    wire p76 = e23 ^ p11;
    wire p77 = e22 ^ p24;
    wire p78 = e12 ^ p28;
    wire p79 = e11 ^ p25;
    wire p80 = e10 ^ p58;
    wire p81 = e3 ^ p38;
    wire p82 = e2 ^ p44;
    wire p83 = p2 ^ p35;
    wire p84 = p5 ^ p16;
    wire p85 = p7 ^ p36;
    wire p86 = p8 ^ p21;
    wire p87 = p9 ^ p27;
    wire p88 = p23 ^ p29;
    wire p89 = d[62] ^ d[55];
    wire p90 = d[62] ^ d[51];
    wire p91 = d[61] ^ p54;
    wire p92 = d[59] ^ d[44];
    wire p93 = d[59] ^ p30;
    wire p94 = d[58] ^ e16;
    wire p95 = d[57] ^ p39;
    wire p96 = d[54] ^ p15;
    wire p97 = d[52] ^ e31;
    wire p98 = d[50] ^ e20;
    wire p99 = d[48] ^ e19;
    wire p100 = d[43] ^ e18;
    wire p101 = d[43] ^ p8;
    wire p102 = d[42] ^ e17;
    wire p103 = d[42] ^ e1;
    wire p104 = d[40] ^ e1;
    wire p105 = d[40] ^ p74;
    wire p106 = d[39] ^ p12;
    wire p107 = d[35] ^ p28;
    wire p108 = d[32] ^ p41;
    wire p109 = e30 ^ e16;
    wire p110 = e29 ^ p19;
    wire p111 = e28 ^ e3;
    wire p112 = e28 ^ p31;
    wire p113 = e26 ^ p32;
    wire p114 = e21 ^ p34;
    wire p115 = e16 ^ p86;
    wire p116 = e15 ^ e10;
    wire p117 = e13 ^ p76;
    wire p118 = e12 ^ p56;
    wire p119 = e11 ^ p40;
    wire p120 = e7 ^ p47;
    wire p121 = e5 ^ p17;
    wire p122 = e4 ^ p34;
    wire p123 = p0 ^ p17;
    wire p124 = p3 ^ p51;
    wire p125 = p5 ^ p75;
    wire p126 = p10 ^ p22;
    wire p127 = p10 ^ p36;
    wire p128 = p11 ^ p40;
    wire p129 = p11 ^ p49;
    wire p130 = p13 ^ p37;
    wire p131 = p14 ^ p50;
    wire p132 = p16 ^ p55;
    wire p133 = p20 ^ p123;
    wire p134 = p23 ^ p64;
    wire p135 = p26 ^ p43;
    wire p136 = p27 ^ p38;
    wire p137 = p28 ^ p48;
    wire p138 = p31 ^ p60;
    wire p139 = p41 ^ p66;
    wire p140 = p43 ^ p88;
    wire p141 = p46 ^ p59;
    wire p142 = p46 ^ p83;
    wire p143 = p50 ^ p77;
    wire p144 = p53 ^ p62;
    wire p145 = p57 ^ p72;
    wire p146 = p61 ^ p96;
    wire p147 = p63 ^ p82;
    wire p148 = p65 ^ p126;
    wire p149 = p70 ^ p85;
    wire p150 = p73 ^ p98;
    wire p151 = p79 ^ p139;
    wire p152 = p100 ^ p143;
    assign n[0] = p152 ^ (((p33 ^ (e19 ^ p3)) ^ p93) ^ (p136 ^ (p32 ^ (p68 ^ p28))));
    assign n[1] = ((p112 ^ ((d[44] ^ d[37]) ^ p8)) ^ p61) ^ (p142 ^ (p137 ^ (p52 ^ p84)));
    assign n[2] = ((p106 ^ p144) ^ ((d[38] ^ p29) ^ p49)) ^ ((p122 ^ p131) ^ (p132 ^ (p39 ^ p40)));
    assign n[3] = (p129 ^ p138) ^ (((p121 ^ (e24 ^ e22)) ^ p56) ^ (p132 ^ ((p68 ^ p89) ^ (p18 ^
        p109))));
    assign n[4] = (p80 ^ p142) ^ (p151 ^ ((p31 ^ p105) ^ (p117 ^ (p6 ^ p21))));
    assign n[5] = (p128 ^ ((e20 ^ (d[48] ^ d[36])) ^ (p1 ^ p21))) ^ (p125 ^ (p113 ^ p120));
    assign n[6] = ((p47 ^ p88) ^ (p101 ^ (p4 ^ p66))) ^ (p141 ^ ((p111 ^ p116) ^ ((d[60] ^ e2) ^
        p45)));
    assign n[7] = ((p57 ^ p91) ^ (p117 ^ p134)) ^ (((p92 ^ p33) ^ (p74 ^ p111)) ^ ((p121 ^ (d[50] ^
        e17)) ^ p122));
    assign n[8] = (p80 ^ p149) ^ ((p42 ^ p75) ^ (p124 ^ (p73 ^ ((d[58] ^ e27) ^ (p14 ^ p90)))));
    assign n[9] = (((d[63] ^ e25) ^ (e6 ^ p67)) ^ ((p94 ^ p104) ^ p63)) ^ ((p113 ^ p114) ^ (p140 ^
        p148));
    assign n[10] = p146 ^ ((p110 ^ (e5 ^ p31)) ^ (p145 ^ (p54 ^ p69)));
    assign n[11] = (((e27 ^ e22) ^ p36) ^ (p40 ^ p79)) ^ ((p91 ^ (p67 ^ p99)) ^ (p71 ^ p115));
    assign n[12] = p152 ^ ((p60 ^ ((d[62] ^ e12) ^ p36)) ^ ((p47 ^ p55) ^ (p69 ^ (p26 ^ p97))));
    assign n[13] = ((p24 ^ p30) ^ (p41 ^ (p2 ^ p53))) ^ (((p59 ^ p64) ^ (p103 ^ (d[44] ^ e8))) ^
        (p71 ^ p150));
    assign n[14] = ((p24 ^ (p67 ^ (d[51] ^ (d[60] ^ d[52])))) ^ p80) ^ (p125 ^ (p95 ^ p127));
    assign n[15] = ((p78 ^ (p10 ^ p13)) ^ ((p29 ^ p97) ^ (p104 ^ (e10 ^ p9)))) ^ (p129 ^ p151);
    assign n[16] = (p71 ^ p81) ^ (((p4 ^ p54) ^ ((e7 ^ p16) ^ (p89 ^ (d[59] ^ d[57])))) ^ p147);
    assign n[17] = ((p99 ^ p51) ^ (p112 ^ (p6 ^ p33))) ^ (p118 ^ (p85 ^ p148));
    assign n[18] = p146 ^ ((p135 ^ (p21 ^ p102)) ^ (((e9 ^ e2) ^ p38) ^ (p55 ^ p134)));
    assign n[19] = (p119 ^ p150) ^ ((p31 ^ p78) ^ (p49 ^ p95));
    assign n[20] = (p114 ^ p115) ^ (((e0 ^ p62) ^ p15) ^ (p32 ^ (p90 ^ p31)));
    assign n[21] = (p145 ^ ((p2 ^ p68) ^ p51)) ^ (((p20 ^ (d[33] ^ e1)) ^ p42) ^ (p46 ^ p81));
    assign n[22] = (p124 ^ (p57 ^ p84)) ^ ((p101 ^ ((d[46] ^ d[42]) ^ p7)) ^ ((p22 ^ p53) ^ p108));
    assign n[23] = p141 ^ (((d[53] ^ d[52]) ^ (p0 ^ p92)) ^ (p87 ^ p106));
    assign n[24] = (p136 ^ (p30 ^ p47)) ^ (((e17 ^ (d[47] ^ e30)) ^ p82) ^ (p128 ^ p131));
    assign n[25] = (((d[49] ^ e30) ^ p70) ^ (p130 ^ p133)) ^ (p138 ^ ((p4 ^ p12) ^ p137));
    assign n[26] = (p140 ^ ((e11 ^ e4) ^ p38)) ^ ((p44 ^ p84) ^ (p87 ^ p58));
    assign n[27] = ((p44 ^ p110) ^ ((p76 ^ p102) ^ ((d[34] ^ e6) ^ (p0 ^ (d[41] ^ d[36]))))) ^ (p118
        ^ (p77 ^ p93));
    assign n[28] = ((p34 ^ p69) ^ (p107 ^ p130)) ^ (((d[55] ^ p25) ^ (p43 ^ p103)) ^ p149);
    assign n[29] = (p120 ^ (p72 ^ (e8 ^ p19))) ^ (((p26 ^ p109) ^ (p116 ^ (d[35] ^ e19))) ^ p147);
    assign n[30] = ((p83 ^ p107) ^ ((d[39] ^ p94) ^ p56)) ^ ((p81 ^ p108) ^ (p119 ^ p127));
    assign n[31] = (((e20 ^ p65) ^ p78) ^ (p86 ^ p87)) ^ ((p105 ^ p133) ^ (p135 ^ p144));
endmodule

// Takes 8 zero bits back out: u = x^-8 T(x) mod g(x).
module crc32c_d64_trim8 (
    input  logic [31:0] t,
    output logic [31:0] u
);
    wire p0 = t[31] ^ t[29];
    wire p1 = t[30] ^ t[28];
    wire p2 = t[27] ^ t[26];
    wire p3 = t[25] ^ t[24];
    wire p4 = t[27] ^ p0;
    wire p5 = t[26] ^ p1;
    wire p6 = t[24] ^ p2;
    wire p7 = t[31] ^ p1;
    wire p8 = t[25] ^ p2;
    wire p9 = p0 ^ p3;
    wire p10 = t[29] ^ p3;
    wire p11 = t[28] ^ p3;
    wire p12 = p0 ^ p6;
    assign u[0] = t[30] ^ t[24];
    assign u[1] = t[31] ^ t[25];
    assign u[2] = t[26];
    assign u[3] = t[27];
    assign u[4] = t[24] ^ p1;
    assign u[5] = t[30] ^ p9;
    assign u[6] = p3 ^ (t[31] ^ t[26]);
    assign u[7] = p3 ^ (t[30] ^ p2);
    assign u[8] = p8 ^ (t[0] ^ (t[31] ^ t[28]));
    assign u[9] = p6 ^ (p1 ^ (t[29] ^ t[1]));
    assign u[10] = p11 ^ (t[2] ^ p4);
    assign u[11] = p5 ^ (t[3] ^ (t[29] ^ t[25]));
    assign u[12] = t[4] ^ p12;
    assign u[13] = (t[27] ^ t[5]) ^ p11;
    assign u[14] = p10 ^ (t[6] ^ p5);
    assign u[15] = p8 ^ (p0 ^ (t[30] ^ t[7]));
    assign u[16] = p7 ^ (t[8] ^ p2);
    assign u[17] = (t[28] ^ t[9]) ^ p4;
    assign u[18] = (t[29] ^ t[28]) ^ (t[24] ^ t[10]);
    assign u[19] = t[11] ^ p10;
    assign u[20] = (t[30] ^ t[26]) ^ (t[25] ^ t[12]);
    assign u[21] = p6 ^ (t[13] ^ (t[31] ^ t[30]));
    assign u[22] = p7 ^ (p3 ^ (t[27] ^ t[14]));
    assign u[23] = p9 ^ (t[15] ^ p5);
    assign u[24] = p9 ^ (t[16] ^ p2);
    assign u[25] = p8 ^ (t[17] ^ p1);
    assign u[26] = (t[18] ^ p1) ^ p12;
    assign u[27] = p4 ^ (p1 ^ (t[25] ^ t[19]));
    assign u[28] = p5 ^ (t[20] ^ p0);
    assign u[29] = (t[30] ^ t[21]) ^ p4;
    assign u[30] = t[22] ^ p7;
    assign u[31] = t[23] ^ p0;
endmodule

// Takes 16 zero bits back out: u = x^-16 T(x) mod g(x).
module crc32c_d64_trim16 (
    input  logic [31:0] t,
    output logic [31:0] u
);
    wire p0 = t[27] ^ t[26];
    wire p1 = t[25] ^ t[22];
    wire p2 = t[31] ^ t[23];
    wire p3 = t[30] ^ t[29];
    wire p4 = t[24] ^ t[21];
    wire p5 = t[20] ^ t[19];
    wire p6 = t[18] ^ t[17];
    wire p7 = t[28] ^ p0;
    wire p8 = t[16] ^ p1;
    wire p9 = p2 ^ p4;
    wire p10 = t[17] ^ t[16];
    wire p11 = t[30] ^ p6;
    wire p12 = t[29] ^ p9;
    wire p13 = t[28] ^ p5;
    wire p14 = t[27] ^ p3;
    wire p15 = t[24] ^ p7;
    wire p16 = t[26] ^ t[20];
    wire p17 = t[25] ^ p3;
    wire p18 = t[21] ^ p6;
    wire p19 = t[18] ^ p3;
    wire p20 = p0 ^ p2;
    wire p21 = t[31] ^ t[26];
    wire p22 = t[30] ^ t[18];
    wire p23 = t[29] ^ p6;
    wire p24 = t[28] ^ t[19];
    wire p25 = t[27] ^ t[20];
    wire p26 = t[25] ^ p12;
    wire p27 = t[24] ^ p8;
    wire p28 = t[23] ^ t[22];
    wire p29 = t[22] ^ p13;
    wire p30 = t[19] ^ p1;
    wire p31 = p1 ^ p9;
    wire p32 = p4 ^ p10;
    wire p33 = p4 ^ p16;
    wire p34 = p5 ^ p11;
    wire p35 = p18 ^ p20;
    assign u[0] = p15 ^ (p3 ^ p8);
    assign u[1] = (t[17] ^ p2) ^ (p7 ^ p17);
    assign u[2] = p15 ^ (t[31] ^ p19);
    assign u[3] = p14 ^ (p24 ^ (t[31] ^ t[25]));
    assign u[4] = (t[31] ^ p25) ^ p27;
    assign u[5] = p32 ^ (p28 ^ p14);
    assign u[6] = p23 ^ (t[16] ^ p20);
    assign u[7] = p23 ^ ((t[26] ^ t[19]) ^ p8);
    assign u[8] = (t[23] ^ p0) ^ p34;
    assign u[9] = (p21 ^ p8) ^ (p19 ^ (t[21] ^ p5));
    assign u[10] = (p10 ^ p13) ^ p26;
    assign u[11] = (p1 ^ p3) ^ (p6 ^ p33);
    assign u[12] = (p24 ^ (t[18] ^ t[16])) ^ p12;
    assign u[13] = p7 ^ (p5 ^ p10);
    assign u[14] = p33 ^ (p8 ^ p11);
    assign u[15] = p30 ^ p35;
    assign u[16] = p15 ^ ((t[18] ^ t[0]) ^ (p5 ^ p28));
    assign u[17] = ((t[29] ^ t[27]) ^ (t[25] ^ t[23])) ^ (p13 ^ (t[1] ^ p4));
    assign u[18] = (t[21] ^ t[16]) ^ (t[2] ^ p25);
    assign u[19] = (t[3] ^ p0) ^ (p17 ^ p32);
    assign u[20] = (p1 ^ (t[31] ^ t[4])) ^ (p7 ^ p11);
    assign u[21] = p27 ^ ((t[19] ^ t[5]) ^ (p2 ^ p22));
    assign u[22] = (p10 ^ p14) ^ ((t[6] ^ p2) ^ p29);
    assign u[23] = p35 ^ ((t[20] ^ t[7]) ^ p8);
    assign u[24] = ((t[23] ^ t[19]) ^ (t[16] ^ t[8])) ^ (p17 ^ p18);
    assign u[25] = p34 ^ ((t[24] ^ t[22]) ^ (t[9] ^ p21));
    assign u[26] = (p9 ^ p19) ^ ((t[10] ^ (t[26] ^ t[16])) ^ p29);
    assign u[27] = p31 ^ (p14 ^ (p5 ^ (t[17] ^ t[11])));
    assign u[28] = p31 ^ ((t[28] ^ t[12]) ^ (p16 ^ p22));
    assign u[29] = p12 ^ (p30 ^ (t[13] ^ p0));
    assign u[30] = p15 ^ ((t[20] ^ t[14]) ^ (p1 ^ (t[30] ^ t[23])));
    assign u[31] = (t[15] ^ p7) ^ p26;
endmodule

// Takes 32 zero bits back out: u = x^-32 T(x) mod g(x).
module crc32c_d64_trim32 (
    input  logic [31:0] t,
    output logic [31:0] u
);
    wire p0 = t[26] ^ t[10];
    wire p1 = t[27] ^ t[11];
    wire p2 = t[25] ^ t[22];
    wire p3 = t[21] ^ t[13];
    wire p4 = t[23] ^ t[9];
    wire p5 = t[31] ^ t[15];
    wire p6 = t[30] ^ t[14];
    wire p7 = t[29] ^ t[18];
    wire p8 = t[8] ^ t[6];
    wire p9 = t[28] ^ t[12];
    wire p10 = t[7] ^ t[5];
    wire p11 = t[19] ^ t[4];
    wire p12 = t[2] ^ p0;
    wire p13 = t[1] ^ p2;
    wire p14 = t[0] ^ p3;
    wire p15 = t[24] ^ t[3];
    wire p16 = t[17] ^ p4;
    wire p17 = t[16] ^ p6;
    wire p18 = t[20] ^ p1;
    wire p19 = p7 ^ p14;
    wire p20 = p8 ^ p11;
    wire p21 = p5 ^ p9;
    wire p22 = t[22] ^ p12;
    wire p23 = p10 ^ p15;
    wire p24 = t[19] ^ p13;
    wire p25 = t[17] ^ t[9];
    wire p26 = t[8] ^ p10;
    wire p27 = t[7] ^ p1;
    wire p28 = t[5] ^ p17;
    wire p29 = t[3] ^ p19;
    wire p30 = t[29] ^ p6;
    wire p31 = t[28] ^ p4;
    wire p32 = t[26] ^ p11;
    wire p33 = t[25] ^ t[14];
    wire p34 = t[23] ^ t[16];
    wire p35 = t[23] ^ p22;
    wire p36 = t[21] ^ t[4];
    wire p37 = t[21] ^ p5;
    wire p38 = t[20] ^ p21;
    wire p39 = t[19] ^ p16;
    wire p40 = t[18] ^ p2;
    wire p41 = t[16] ^ p8;
    wire p42 = t[12] ^ p5;
    wire p43 = t[10] ^ t[2];
    wire p44 = t[6] ^ t[1];
    wire p45 = t[0] ^ p13;
    wire p46 = p0 ^ p25;
    wire p47 = p3 ^ p7;
    wire p48 = p9 ^ p18;
    wire p49 = p12 ^ p16;
    wire p50 = t[31] ^ p20;
    wire p51 = t[30] ^ p1;
    wire p52 = t[29] ^ t[3];
    wire p53 = t[28] ^ t[11];
    wire p54 = t[27] ^ p13;
    wire p55 = t[24] ^ t[9];
    wire p56 = t[17] ^ t[3];
    wire p57 = t[15] ^ t[7];
    wire p58 = t[15] ^ p23;
    wire p59 = t[14] ^ p42;
    wire p60 = t[13] ^ p18;
    wire p61 = t[6] ^ t[4];
    wire p62 = t[1] ^ p6;
    wire p63 = p4 ^ p28;
    wire p64 = p7 ^ p39;
    wire p65 = p9 ^ p16;
    wire p66 = p12 ^ p45;
    wire p67 = p14 ^ p24;
    wire p68 = p15 ^ p27;
    wire p69 = p18 ^ p44;
    wire p70 = p19 ^ p23;
    wire p71 = p20 ^ p31;
    wire p72 = p20 ^ p37;
    wire p73 = p21 ^ p26;
    wire p74 = p33 ^ p57;
    wire p75 = p36 ^ p41;
    assign u[0] = ((p55 ^ (t[25] ^ t[19])) ^ p19) ^ (p48 ^ (p17 ^ (t[10] ^ p8)));
    assign u[1] = ((p3 ^ (t[11] ^ t[7])) ^ p24) ^ (p38 ^ (p30 ^ p46));
    assign u[2] = (p47 ^ (t[8] ^ p17)) ^ ((p18 ^ p42) ^ p35);
    assign u[3] = ((t[22] ^ p1) ^ (p3 ^ p15)) ^ (p39 ^ (p17 ^ p21));
    assign u[4] = ((t[22] ^ t[0]) ^ p16) ^ (p51 ^ p72);
    assign u[5] = p67 ^ ((p10 ^ (t[31] ^ t[23])) ^ (p30 ^ (p1 ^ p8)));
    assign u[6] = ((p5 ^ p34) ^ p19) ^ (p24 ^ (p12 ^ p27));
    assign u[7] = p29 ^ (p49 ^ (t[6] ^ p13));
    assign u[8] = p35 ^ (p68 ^ (p62 ^ (t[18] ^ p11)));
    assign u[9] = p63 ^ ((p61 ^ (p5 ^ p43)) ^ p29);
    assign u[10] = (p38 ^ p54) ^ ((p26 ^ (t[4] ^ p25)) ^ p29);
    assign u[11] = (p22 ^ p28) ^ (p71 ^ (t[1] ^ p47));
    assign u[12] = (p40 ^ (t[2] ^ p34)) ^ (p73 ^ (p56 ^ p14));
    assign u[13] = ((p0 ^ p36) ^ (p56 ^ (t[30] ^ t[23]))) ^ (p45 ^ p48);
    assign u[14] = (t[20] ^ p50) ^ (p63 ^ p66);
    assign u[15] = (p23 ^ p37) ^ (p49 ^ p69);
    assign u[16] = (p40 ^ (p9 ^ p43)) ^ (p68 ^ p75);
    assign u[17] = (p32 ^ (p2 ^ p52)) ^ (p65 ^ ((t[13] ^ t[11]) ^ p26));
    assign u[18] = ((t[25] ^ t[21]) ^ (t[5] ^ t[0])) ^ (p32 ^ (p34 ^ p53));
    assign u[19] = p67 ^ (p28 ^ (p46 ^ (p53 ^ (t[18] ^ t[8]))));
    assign u[20] = (p22 ^ p59) ^ (p69 ^ p64);
    assign u[21] = (p52 ^ (t[2] ^ t[0])) ^ (p74 ^ (p4 ^ p8));
    assign u[22] = (p74 ^ p48) ^ ((p44 ^ p32) ^ p29);
    assign u[23] = p66 ^ ((p55 ^ p61) ^ ((t[18] ^ t[15]) ^ (t[11] ^ p10)));
    assign u[24] = p70 ^ ((t[2] ^ (t[26] ^ t[20])) ^ (p31 ^ p62));
    assign u[25] = (p30 ^ (p15 ^ p43)) ^ (p54 ^ p72);
    assign u[26] = (p59 ^ (t[27] ^ p20)) ^ (p35 ^ p70);
    assign u[27] = (p58 ^ p60) ^ (p71 ^ (p13 ^ p17));
    assign u[28] = (p38 ^ p49) ^ (p75 ^ ((t[29] ^ t[24]) ^ (p10 ^ p33)));
    assign u[29] = (p51 ^ p58) ^ ((p2 ^ p41) ^ (p46 ^ p47));
    assign u[30] = (p50 ^ p65) ^ ((p0 ^ p17) ^ (p27 ^ p40));
    assign u[31] = ((t[24] ^ p0) ^ p60) ^ (p73 ^ p64);
endmodule

// The CRC appears 4 clocks after the last beat is taken, and the next message may start at once.
module crc32c_d64 (
    input  logic       clk,
    input  logic       rst_n,
    input  logic       valid,      // a beat is present
    input  logic       last,       // it is the last beat of its message
    input  logic [2:0] empty,      // on the last beat, how many top lanes hold no message
    input  logic [63:0] data,      // byte 0, the first on the wire, in the lowest lane
    output logic       crc_valid,
    output logic [31:0] crc
);
    localparam logic [31:0] INIT   = 32'hFFFFFFFF;
    localparam logic [31:0] XOROUT = 32'hFFFFFFFF;

    logic [31:0] s, n;                // the register and its next value

    // The lanes past the end of the message read as zeros.
    logic [7:0] keep;
    logic [63:0] d;
    assign keep[0] = 1'b1;
    assign keep[1] = !(last && empty >= 3'd7);
    assign keep[2] = !(last && empty >= 3'd6);
    assign keep[3] = !(last && empty >= 3'd5);
    assign keep[4] = !(last && empty >= 3'd4);
    assign keep[5] = !(last && empty >= 3'd3);
    assign keep[6] = !(last && empty >= 3'd2);
    assign keep[7] = !(last && empty >= 3'd1);
    assign d[7:0] = data[7:0] & {8{keep[0]}};
    assign d[15:8] = data[15:8] & {8{keep[1]}};
    assign d[23:16] = data[23:16] & {8{keep[2]}};
    assign d[31:24] = data[31:24] & {8{keep[3]}};
    assign d[39:32] = data[39:32] & {8{keep[4]}};
    assign d[47:40] = data[47:40] & {8{keep[5]}};
    assign d[55:48] = data[55:48] & {8{keep[6]}};
    assign d[63:56] = data[63:56] & {8{keep[7]}};

    crc32c_d64_step step (.s(s), .d(d), .n(n));

    // The register starts again as soon as a message ends.
    always_ff @(posedge clk) begin
        if (!rst_n)     s <= INIT;
        else if (valid) s <= last ? INIT : n;
    end

    // The finished register leaves the loop, and each stage takes some zeros back out.
    logic [31:0] t0;
    logic        v0;
    logic [2:0]  z0;
    always_ff @(posedge clk) begin
        v0 <= rst_n && valid && last;
        t0 <= n;
        z0 <= empty;
    end

    logic [31:0] u0, t1;
    logic        v1;
    logic [2:1]  z1;
    crc32c_d64_trim8 trim8 (.t(t0), .u(u0));
    always_ff @(posedge clk) begin
        v1 <= rst_n && v0;
        t1 <= z0[0] ? u0 : t0;
        z1 <= z0[2:1];
    end

    logic [31:0] u1, t2;
    logic        v2;
    logic [2:2]  z2;
    crc32c_d64_trim16 trim16 (.t(t1), .u(u1));
    always_ff @(posedge clk) begin
        v2 <= rst_n && v1;
        t2 <= z1[1] ? u1 : t1;
        z2 <= z1[2:2];
    end

    logic [31:0] u2, t3;
    logic        v3;
    crc32c_d64_trim32 trim32 (.t(t2), .u(u2));
    always_ff @(posedge clk) begin
        v3 <= rst_n && v2;
        t3 <= z2[2] ? u2 : t2;
    end

    assign crc_valid = v3;
    assign crc       = t3 ^ XOROUT;
endmodule
