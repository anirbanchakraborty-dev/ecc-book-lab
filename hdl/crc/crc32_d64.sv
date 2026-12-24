// crc32_d64.sv
//
// CRC-32, eight bytes a clock.
// Written by gen_crc.py. Change the generator and run it again, not this file.
//
//   width 32, polynomial 04C11DB7, initial value FFFFFFFF,
//   refin true, refout true, final XOR FFFFFFFF, 64 bits a clock
//   452 XOR gates in the step, 7 levels of them in the loop
//
// From "Project: Parallel CRC Generator" in Error Correction Coding.

// One word of the division: n = (x^W S(x) + x^r M(x)) mod g(x).
// e0 is the first bit on the wire plus the register bit it meets.
module crc32_d64_step (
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
    wire p0 = e13 ^ e3;
    wire p1 = d[39] ^ e19;
    wire p2 = d[32] ^ e11;
    wire p3 = d[35] ^ e12;
    wire p4 = e16 ^ e6;
    wire p5 = e9 ^ e4;
    wire p6 = d[54] ^ d[36];
    wire p7 = d[37] ^ e8;
    wire p8 = d[34] ^ e5;
    wire p9 = d[56] ^ e31;
    wire p10 = d[55] ^ e30;
    wire p11 = d[47] ^ p0;
    wire p12 = d[46] ^ e7;
    wire p13 = d[63] ^ p1;
    wire p14 = d[57] ^ e14;
    wire p15 = d[45] ^ p2;
    wire p16 = d[44] ^ e15;
    wire p17 = d[38] ^ e18;
    wire p18 = d[62] ^ d[50];
    wire p19 = d[61] ^ d[49];
    wire p20 = d[60] ^ d[48];
    wire p21 = d[59] ^ d[51];
    wire p22 = d[58] ^ d[42];
    wire p23 = d[53] ^ e26;
    wire p24 = d[52] ^ e25;
    wire p25 = d[43] ^ e23;
    wire p26 = d[41] ^ e21;
    wire p27 = d[40] ^ e20;
    wire p28 = e22 ^ e2;
    wire p29 = e27 ^ e24;
    wire p30 = e17 ^ e10;
    wire p31 = e1 ^ p6;
    wire p32 = e0 ^ p3;
    wire p33 = p5 ^ p10;
    wire p34 = d[33] ^ p4;
    wire p35 = e29 ^ e28;
    wire p36 = p7 ^ p8;
    wire p37 = p9 ^ p19;
    wire p38 = e22 ^ p17;
    wire p39 = e7 ^ p22;
    wire p40 = p14 ^ p18;
    wire p41 = d[62] ^ p25;
    wire p42 = d[61] ^ p8;
    wire p43 = d[60] ^ p26;
    wire p44 = d[54] ^ p29;
    wire p45 = d[39] ^ p9;
    wire p46 = d[34] ^ e12;
    wire p47 = d[33] ^ e11;
    wire p48 = e29 ^ p11;
    wire p49 = e26 ^ p13;
    wire p50 = e25 ^ p15;
    wire p51 = e24 ^ p16;
    wire p52 = e16 ^ p24;
    wire p53 = e10 ^ e2;
    wire p54 = e5 ^ p37;
    wire p55 = e0 ^ p36;
    wire p56 = p12 ^ p20;
    wire p57 = p31 ^ p35;
    wire p58 = d[63] ^ e21;
    wire p59 = d[59] ^ e1;
    wire p60 = d[58] ^ e30;
    wire p61 = d[57] ^ e9;
    wire p62 = d[56] ^ e8;
    wire p63 = d[55] ^ e28;
    wire p64 = d[52] ^ p27;
    wire p65 = d[49] ^ e27;
    wire p66 = d[48] ^ p30;
    wire p67 = d[45] ^ p21;
    wire p68 = d[42] ^ d[40];
    wire p69 = d[38] ^ p28;
    wire p70 = d[36] ^ p32;
    wire p71 = d[32] ^ e13;
    wire p72 = e28 ^ p11;
    wire p73 = e23 ^ p23;
    wire p74 = e20 ^ p41;
    wire p75 = e18 ^ p27;
    wire p76 = e14 ^ p33;
    wire p77 = e10 ^ p54;
    wire p78 = p3 ^ p4;
    wire p79 = p5 ^ p7;
    wire p80 = p12 ^ p34;
    wire p81 = p12 ^ p57;
    wire p82 = p15 ^ p16;
    wire p83 = p53 ^ p55;
    wire p84 = d[63] ^ e17;
    wire p85 = d[62] ^ p33;
    wire p86 = d[61] ^ e13;
    wire p87 = d[60] ^ d[44];
    wire p88 = d[59] ^ p30;
    wire p89 = d[58] ^ d[38];
    wire p90 = d[57] ^ e4;
    wire p91 = d[56] ^ p32;
    wire p92 = d[55] ^ p26;
    wire p93 = d[53] ^ p43;
    wire p94 = d[51] ^ d[33];
    wire p95 = d[51] ^ p49;
    wire p96 = d[50] ^ d[37];
    wire p97 = d[50] ^ p2;
    wire p98 = d[47] ^ p65;
    wire p99 = d[46] ^ e6;
    wire p100 = d[44] ^ p29;
    wire p101 = d[43] ^ d[40];
    wire p102 = d[41] ^ e17;
    wire p103 = d[39] ^ p15;
    wire p104 = d[37] ^ e4;
    wire p105 = d[36] ^ p45;
    wire p106 = d[35] ^ e31;
    wire p107 = d[35] ^ e3;
    wire p108 = d[34] ^ p40;
    wire p109 = d[32] ^ e16;
    wire p110 = e31 ^ p21;
    wire p111 = e30 ^ e5;
    wire p112 = e29 ^ p68;
    wire p113 = e24 ^ p23;
    wire p114 = e23 ^ e1;
    wire p115 = e20 ^ e1;
    wire p116 = e19 ^ p56;
    wire p117 = e15 ^ e2;
    wire p118 = e15 ^ p6;
    wire p119 = e15 ^ p48;
    wire p120 = e12 ^ e11;
    wire p121 = e8 ^ p18;
    wire p122 = e6 ^ p1;
    wire p123 = e3 ^ p28;
    wire p124 = p0 ^ p38;
    wire p125 = p3 ^ p10;
    wire p126 = p4 ^ p36;
    wire p127 = p5 ^ p22;
    wire p128 = p7 ^ p44;
    wire p129 = p11 ^ p81;
    wire p130 = p13 ^ p25;
    wire p131 = p13 ^ p79;
    wire p132 = p14 ^ p33;
    wire p133 = p14 ^ p51;
    wire p134 = p17 ^ p50;
    wire p135 = p17 ^ p83;
    wire p136 = p20 ^ p38;
    wire p137 = p20 ^ p76;
    wire p138 = p24 ^ p42;
    wire p139 = p24 ^ p75;
    wire p140 = p27 ^ p42;
    wire p141 = p28 ^ p127;
    wire p142 = p30 ^ p52;
    wire p143 = p39 ^ p47;
    wire p144 = p44 ^ p60;
    wire p145 = p46 ^ p52;
    wire p146 = p46 ^ p96;
    wire p147 = p49 ^ p63;
    wire p148 = p62 ^ p143;
    wire p149 = p70 ^ p117;
    wire p150 = p73 ^ p85;
    assign n[0] = (p76 ^ (p34 ^ p64)) ^ ((p66 ^ (p89 ^ p1)) ^ ((p2 ^ p31) ^ (p107 ^ (d[34] ^
        e27))));
    assign n[1] = ((p45 ^ p75) ^ (p88 ^ (p8 ^ p26))) ^ (((p47 ^ p63) ^ (p104 ^ (e7 ^ (d[53] ^
        d[49])))) ^ p149);
    assign n[2] = (p126 ^ ((d[57] ^ e19) ^ p43)) ^ ((p97 ^ (p31 ^ p112)) ^ (p91 ^ p124));
    assign n[3] = (p132 ^ (p69 ^ p122)) ^ (((p25 ^ p39) ^ (p86 ^ p102)) ^ ((p115 ^ (d[37] ^ p94)) ^
        p70));
    assign n[4] = p135 ^ (((p59 ^ (e21 ^ e14)) ^ p105) ^ ((p41 ^ p51) ^ (p64 ^ (p0 ^ p39))));
    assign n[5] = (p133 ^ (p69 ^ (p101 ^ p4))) ^ (((p59 ^ p107) ^ p50) ^ (p93 ^ p131));
    assign n[6] = (p138 ^ ((e14 ^ e6) ^ p125)) ^ ((((d[42] ^ d[41]) ^ p28) ^ (p114 ^ (e27 ^ e26))) ^
        (p82 ^ p116));
    assign n[7] = (((e8 ^ (d[45] ^ d[42])) ^ p37) ^ p149) ^ (((p23 ^ p29) ^ p72) ^ (p74 ^ p80));
    assign n[8] = (p108 ^ (p79 ^ p100)) ^ ((((d[48] ^ d[43]) ^ p58) ^ (p109 ^ (e25 ^ e17))) ^ p129);
    assign n[9] = ((p57 ^ p98) ^ p95) ^ ((p123 ^ p82) ^ (p126 ^ p139));
    assign n[10] = (p81 ^ p103) ^ (((d[58] ^ e14) ^ p73) ^ (p146 ^ (p26 ^ p53)));
    assign n[11] = (p128 ^ ((d[46] ^ p21) ^ p69)) ^ ((p125 ^ (p68 ^ p47)) ^ p119);
    assign n[12] = (p105 ^ p145) ^ (p137 ^ (((d[41] ^ d[38]) ^ p25) ^ p72));
    assign n[13] = (p54 ^ p133) ^ ((p112 ^ p66) ^ (((d[39] ^ d[35]) ^ p23) ^ (p71 ^ p104)));
    assign n[14] = ((p65 ^ p118) ^ ((d[41] ^ e5) ^ p34)) ^ ((p40 ^ (p101 ^ p60)) ^ p134);
    assign n[15] = ((p102 ^ p110) ^ p80) ^ ((p146 ^ (p22 ^ p16)) ^ p147);
    assign n[16] = (p148 ^ (p122 ^ (e10 ^ p31))) ^ (p137 ^ ((p67 ^ (d[43] ^ e18)) ^ p48));
    assign n[17] = ((p120 ^ p37) ^ (p64 ^ ((d[59] ^ d[43]) ^ p16))) ^ (p83 ^ (p116 ^ p132));
    assign n[18] = ((p11 ^ p78) ^ ((p89 ^ p61) ^ (p115 ^ p121))) ^ (p77 ^ (p82 ^ p93));
    assign n[19] = (p141 ^ (p40 ^ p66)) ^ (((p58 ^ p86) ^ ((e12 ^ e0) ^ (p6 ^ p21))) ^ (p80 ^
        p103));
    assign n[20] = ((p38 ^ p56) ^ (p78 ^ p98)) ^ (((p21 ^ p71) ^ (p111 ^ p118)) ^ (p74 ^ p131));
    assign n[21] = (p144 ^ ((p19 ^ p87) ^ p97)) ^ (((p58 ^ p106) ^ (p114 ^ (e7 ^ e4))) ^ (p55 ^
        p72));
    assign n[22] = (p144 ^ (p123 ^ (e31 ^ p1))) ^ (((p35 ^ p67) ^ (p120 ^ p121)) ^ (p140 ^ p142));
    assign n[23] = ((p32 ^ p43) ^ ((p0 ^ p2) ^ (p35 ^ p84))) ^ (p150 ^ ((p99 ^ p110) ^ p139));
    assign n[24] = ((p78 ^ p92) ^ (p113 ^ (p39 ^ p84))) ^ ((p48 ^ p136) ^ (p140 ^ ((e11 ^ e9) ^
        p45)));
    assign n[25] = (p148 ^ (p61 ^ p92)) ^ (((p19 ^ p59) ^ p74) ^ (p124 ^ p145));
    assign n[26] = (((e21 ^ e13) ^ p32) ^ (p88 ^ p113)) ^ (((p87 ^ p62) ^ p108) ^ (p130 ^ p141));
    assign n[27] = (((e17 ^ e0) ^ p34) ^ (p51 ^ (p10 ^ p67))) ^ (((p71 ^ p90) ^ p130) ^ (p136 ^
        p138));
    assign n[28] = (p77 ^ p134) ^ (p150 ^ (p100 ^ ((e3 ^ p6) ^ p56)));
    assign n[29] = ((((d[47] ^ d[33]) ^ p90) ^ (p99 ^ (e12 ^ p18))) ^ p77) ^ (p147 ^ (p50 ^ p128));
    assign n[30] = ((p40 ^ (e4 ^ p111)) ^ p95) ^ (p129 ^ (p91 ^ p142));
    assign n[31] = p135 ^ (p119 ^ (((d[54] ^ p94) ^ p13) ^ ((p23 ^ p61) ^ (p106 ^ p109))));
endmodule

// Takes 8 zero bits back out: u = x^-8 T(x) mod g(x).
module crc32_d64_trim8 (
    input  logic [31:0] t,
    output logic [31:0] u
);
    wire p0 = t[31] ^ t[29];
    wire p1 = t[30] ^ t[28];
    wire p2 = t[27] ^ t[25];
    wire p3 = t[26] ^ t[24];
    wire p4 = p0 ^ p2;
    wire p5 = p1 ^ p3;
    wire p6 = t[25] ^ p1;
    wire p7 = t[31] ^ t[28];
    wire p8 = t[30] ^ t[29];
    wire p9 = t[30] ^ p4;
    wire p10 = t[27] ^ t[26];
    wire p11 = t[26] ^ p6;
    wire p12 = p0 ^ p10;
    wire p13 = t[31] ^ p11;
    wire p14 = t[29] ^ p5;
    wire p15 = t[27] ^ p1;
    wire p16 = t[27] ^ p3;
    wire p17 = t[24] ^ p2;
    assign u[0] = t[24] ^ p4;
    assign u[1] = p11;
    assign u[2] = p12;
    assign u[3] = p15;
    assign u[4] = t[28] ^ p0;
    assign u[5] = p8;
    assign u[6] = p8 ^ p17;
    assign u[7] = p13;
    assign u[8] = t[0] ^ p12;
    assign u[9] = p6 ^ (p0 ^ (t[24] ^ t[1]));
    assign u[10] = (t[30] ^ t[2]) ^ p16;
    assign u[11] = p7 ^ (t[3] ^ p2);
    assign u[12] = (t[29] ^ t[28]) ^ (t[26] ^ t[4]);
    assign u[13] = p8 ^ (t[27] ^ t[5]);
    assign u[14] = p1 ^ (t[31] ^ t[6]);
    assign u[15] = t[7] ^ p0;
    assign u[16] = (t[24] ^ t[8]) ^ p9;
    assign u[17] = t[9] ^ p13;
    assign u[18] = t[10] ^ p12;
    assign u[19] = t[11] ^ p15;
    assign u[20] = (t[28] ^ t[12]) ^ p17;
    assign u[21] = p16 ^ (t[13] ^ p7);
    assign u[22] = p7 ^ (t[24] ^ t[14]);
    assign u[23] = t[15] ^ (t[29] ^ t[25]);
    assign u[24] = (t[16] ^ p3) ^ p9;
    assign u[25] = t[17] ^ p14;
    assign u[26] = t[18] ^ p9;
    assign u[27] = (t[19] ^ p2) ^ p14;
    assign u[28] = t[20] ^ p5;
    assign u[29] = t[21] ^ p4;
    assign u[30] = p5 ^ (t[22] ^ p4);
    assign u[31] = t[23] ^ p5;
endmodule

// Takes 16 zero bits back out: u = x^-16 T(x) mod g(x).
module crc32_d64_trim16 (
    input  logic [31:0] t,
    output logic [31:0] u
);
    wire p0 = t[24] ^ t[22];
    wire p1 = t[23] ^ t[21];
    wire p2 = t[31] ^ t[20];
    wire p3 = t[30] ^ t[19];
    wire p4 = t[29] ^ t[26];
    wire p5 = t[28] ^ t[25];
    wire p6 = t[27] ^ p1;
    wire p7 = t[18] ^ t[16];
    wire p8 = t[17] ^ p0;
    wire p9 = t[29] ^ p6;
    wire p10 = t[28] ^ p2;
    wire p11 = t[26] ^ p0;
    wire p12 = t[25] ^ p3;
    wire p13 = t[24] ^ p4;
    wire p14 = t[23] ^ t[20];
    wire p15 = t[22] ^ t[17];
    wire p16 = t[31] ^ p1;
    wire p17 = t[30] ^ t[21];
    wire p18 = t[19] ^ t[16];
    wire p19 = t[17] ^ p5;
    wire p20 = p2 ^ p7;
    wire p21 = p6 ^ p8;
    wire p22 = t[29] ^ p15;
    wire p23 = t[27] ^ p11;
    wire p24 = t[27] ^ p13;
    wire p25 = t[25] ^ t[19];
    wire p26 = t[22] ^ p10;
    wire p27 = t[20] ^ p8;
    wire p28 = t[19] ^ p7;
    wire p29 = t[18] ^ p2;
    wire p30 = t[16] ^ p21;
    wire p31 = p3 ^ p7;
    wire p32 = p4 ^ p15;
    wire p33 = p5 ^ p14;
    wire p34 = p16 ^ p32;
    assign u[0] = p19 ^ (p18 ^ p6);
    assign u[1] = (p4 ^ (t[28] ^ t[18])) ^ p27;
    assign u[2] = p9 ^ (t[18] ^ p12);
    assign u[3] = p11 ^ (p3 ^ p10);
    assign u[4] = (t[25] ^ p2) ^ p9;
    assign u[5] = p11 ^ (t[28] ^ p17);
    assign u[6] = (t[21] ^ p18) ^ ((t[31] ^ t[28]) ^ p22);
    assign u[7] = p22 ^ (p14 ^ (t[30] ^ t[18]));
    assign u[8] = p16 ^ (p3 ^ (t[24] ^ t[18]));
    assign u[9] = p10 ^ p30;
    assign u[10] = p28 ^ (p0 ^ (t[29] ^ t[27]));
    assign u[11] = p19 ^ (p3 ^ p14);
    assign u[12] = p29 ^ (t[21] ^ p13);
    assign u[13] = p12 ^ (t[21] ^ (t[27] ^ t[22]));
    assign u[14] = (t[26] ^ t[23]) ^ p26;
    assign u[15] = t[24] ^ p9;
    assign u[16] = (t[0] ^ p3) ^ p30;
    assign u[17] = (p5 ^ (t[23] ^ t[1])) ^ (p8 ^ p29);
    assign u[18] = (p1 ^ p25) ^ ((t[18] ^ t[2]) ^ p13);
    assign u[19] = p23 ^ ((t[20] ^ t[3]) ^ p12);
    assign u[20] = (t[4] ^ p2) ^ (p18 ^ (t[26] ^ t[17]));
    assign u[21] = p33 ^ (t[5] ^ p28);
    assign u[22] = p24 ^ ((t[16] ^ t[6]) ^ p33);
    assign u[23] = p24 ^ (p19 ^ (t[7] ^ p17));
    assign u[24] = p34 ^ (t[8] ^ p31);
    assign u[25] = (p5 ^ p17) ^ (p20 ^ (t[9] ^ p0));
    assign u[26] = (t[10] ^ p25) ^ p34;
    assign u[27] = ((t[26] ^ t[21]) ^ p31) ^ ((t[11] ^ p5) ^ p27);
    assign u[28] = p26 ^ (p7 ^ (t[12] ^ p4));
    assign u[29] = (p3 ^ (t[17] ^ t[13])) ^ p9;
    assign u[30] = (t[14] ^ p12) ^ (p20 ^ p21);
    assign u[31] = p23 ^ (t[15] ^ p20);
endmodule

// Takes 32 zero bits back out: u = x^-32 T(x) mod g(x).
module crc32_d64_trim32 (
    input  logic [31:0] t,
    output logic [31:0] u
);
    wire p0 = t[24] ^ t[6];
    wire p1 = t[23] ^ t[5];
    wire p2 = t[31] ^ t[7];
    wire p3 = t[26] ^ t[8];
    wire p4 = t[22] ^ t[4];
    wire p5 = t[21] ^ t[3];
    wire p6 = t[25] ^ t[2];
    wire p7 = t[17] ^ t[14];
    wire p8 = t[16] ^ t[13];
    wire p9 = t[28] ^ t[10];
    wire p10 = t[27] ^ t[9];
    wire p11 = t[29] ^ p1;
    wire p12 = t[19] ^ t[12];
    wire p13 = t[15] ^ t[0];
    wire p14 = t[1] ^ p0;
    wire p15 = t[20] ^ t[11];
    wire p16 = t[18] ^ p2;
    wire p17 = t[4] ^ p12;
    wire p18 = p4 ^ p10;
    wire p19 = t[30] ^ t[17];
    wire p20 = t[20] ^ p6;
    wire p21 = t[6] ^ p3;
    wire p22 = p11 ^ p14;
    wire p23 = t[31] ^ p13;
    wire p24 = t[16] ^ t[11];
    wire p25 = t[14] ^ p5;
    wire p26 = t[8] ^ p9;
    wire p27 = t[3] ^ p22;
    wire p28 = p3 ^ p16;
    wire p29 = p6 ^ p7;
    wire p30 = t[28] ^ p29;
    wire p31 = t[27] ^ p8;
    wire p32 = t[25] ^ t[7];
    wire p33 = t[19] ^ p28;
    wire p34 = t[18] ^ t[9];
    wire p35 = t[15] ^ p9;
    wire p36 = t[13] ^ p15;
    wire p37 = t[12] ^ p1;
    wire p38 = t[12] ^ p19;
    wire p39 = t[10] ^ p17;
    wire p40 = t[5] ^ p5;
    wire p41 = t[1] ^ p2;
    wire p42 = p13 ^ p21;
    wire p43 = t[31] ^ t[2];
    wire p44 = t[30] ^ t[23];
    wire p45 = t[30] ^ p24;
    wire p46 = t[29] ^ t[10];
    wire p47 = t[29] ^ t[5];
    wire p48 = t[26] ^ p0;
    wire p49 = t[26] ^ p32;
    wire p50 = t[25] ^ p41;
    wire p51 = t[22] ^ p31;
    wire p52 = t[18] ^ t[8];
    wire p53 = t[11] ^ p8;
    wire p54 = t[9] ^ p40;
    wire p55 = t[3] ^ p47;
    wire p56 = t[1] ^ p7;
    wire p57 = t[0] ^ p3;
    wire p58 = t[0] ^ p16;
    wire p59 = p4 ^ p35;
    wire p60 = p4 ^ p42;
    wire p61 = p5 ^ p18;
    wire p62 = p7 ^ p27;
    wire p63 = p8 ^ p20;
    wire p64 = p12 ^ p18;
    wire p65 = p14 ^ p17;
    assign u[0] = (p37 ^ p45) ^ ((p10 ^ (t[3] ^ t[1])) ^ p58);
    assign u[1] = p65 ^ (p26 ^ (p43 ^ (t[17] ^ t[13])));
    assign u[2] = ((t[14] ^ t[7]) ^ p36) ^ (p55 ^ (p6 ^ p34));
    assign u[3] = ((t[30] ^ t[15]) ^ p21) ^ (p25 ^ p39);
    assign u[4] = (p15 ^ (t[15] ^ t[5])) ^ (p18 ^ (p2 ^ p8));
    assign u[5] = ((t[21] ^ t[16]) ^ p26) ^ (p37 ^ (t[6] ^ p7));
    assign u[6] = p27 ^ (p51 ^ (p23 ^ p38));
    assign u[7] = (p16 ^ (t[4] ^ p8)) ^ (p30 ^ (p44 ^ p14));
    assign u[8] = p33 ^ (p55 ^ ((t[24] ^ t[15]) ^ p29));
    assign u[9] = (p17 ^ (p1 ^ p15)) ^ (p42 ^ p50);
    assign u[10] = (p57 ^ (t[18] ^ p0)) ^ ((p5 ^ p43) ^ (p44 ^ p36));
    assign u[11] = (t[24] ^ p25) ^ (p50 ^ p64);
    assign u[12] = (p3 ^ p20) ^ ((t[13] ^ p1) ^ p59);
    assign u[13] = (p11 ^ p25) ^ (p48 ^ (p10 ^ p24));
    assign u[14] = (p32 ^ p38) ^ ((t[27] ^ p0) ^ p59);
    assign u[15] = ((t[28] ^ t[25]) ^ p11) ^ (p53 ^ p28);
    assign u[16] = p62 ^ ((t[0] ^ p24) ^ p33);
    assign u[17] = (p20 ^ (p10 ^ p19)) ^ ((p52 ^ (t[15] ^ t[7])) ^ p65);
    assign u[18] = (p9 ^ p54) ^ (p63 ^ p33);
    assign u[19] = (p21 ^ (t[19] ^ p7)) ^ ((p15 ^ p46) ^ p61);
    assign u[20] = ((t[20] ^ t[16]) ^ p23) ^ ((t[1] ^ p4) ^ (p5 ^ p9));
    assign u[21] = ((t[29] ^ t[2]) ^ p38) ^ (p58 ^ p61);
    assign u[22] = ((t[7] ^ t[0]) ^ p26) ^ (p53 ^ p64);
    assign u[23] = (p26 ^ p36) ^ (p56 ^ ((t[12] ^ t[9]) ^ p11));
    assign u[24] = (p31 ^ (p2 ^ p13)) ^ (p22 ^ ((t[10] ^ t[2]) ^ p25));
    assign u[25] = (p37 ^ (p0 ^ p52)) ^ (p30 ^ (p18 ^ p23));
    assign u[26] = p27 ^ ((p34 ^ p35) ^ (p49 ^ (t[19] ^ p8)));
    assign u[27] = p62 ^ ((p20 ^ p57) ^ ((t[31] ^ p34) ^ p39));
    assign u[28] = (p48 ^ p39) ^ (p63 ^ ((t[23] ^ t[21]) ^ p23));
    assign u[29] = (p56 ^ (t[24] ^ p15)) ^ (p51 ^ (p40 ^ p49));
    assign u[30] = (p30 ^ p54) ^ ((p41 ^ p45) ^ p60);
    assign u[31] = ((t[11] ^ t[2]) ^ (p19 ^ p46)) ^ p60;
endmodule

// The CRC appears 4 clocks after the last beat is taken, and the next message may start at once.
module crc32_d64 (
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

    crc32_d64_step step (.s(s), .d(d), .n(n));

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
    crc32_d64_trim8 trim8 (.t(t0), .u(u0));
    always_ff @(posedge clk) begin
        v1 <= rst_n && v0;
        t1 <= z0[0] ? u0 : t0;
        z1 <= z0[2:1];
    end

    logic [31:0] u1, t2;
    logic        v2;
    logic [2:2]  z2;
    crc32_d64_trim16 trim16 (.t(t1), .u(u1));
    always_ff @(posedge clk) begin
        v2 <= rst_n && v1;
        t2 <= z1[1] ? u1 : t1;
        z2 <= z1[2:2];
    end

    logic [31:0] u2, t3;
    logic        v3;
    crc32_d64_trim32 trim32 (.t(t2), .u(u2));
    always_ff @(posedge clk) begin
        v3 <= rst_n && v2;
        t3 <= z2[2] ? u2 : t2;
    end

    assign crc_valid = v3;
    assign crc       = t3 ^ XOROUT;
endmodule
