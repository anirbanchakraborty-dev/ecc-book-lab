// gf_formal.sv
//
// The formal wrapper "Project: GF Arithmetic Library" hands to a solver. It is
// not a circuit to build: it states what the library must guarantee, and the
// solver searches every pair of inputs for a case that breaks it.
//
//     a, b --> gf_mul         --> p_ab     a, b --> gf_mul_school --> p_sch
//     b, a --> gf_mul         --> p_ba     a    --> gf_sqr        --> sq
//     b    --> gf_cmul (G)    --> cm       a    --> gf_inv        --> inv
//     a, inv --> gf_mul       --> chk      a, a --> gf_mul        --> p_aa
//
// The inputs a and b are free, so the solver may pick any of the 2^(2m) pairs.
// CHECK picks which guarantees are asserted, so that each can be timed alone:
//
//     1  equivalence     p_ab = p_sch, the matrix and schoolbook forms agree
//     2  commutativity   p_ab = p_ba
//     3  inverse         chk = 1 when a is not 0, and inv = 0 when a is 0
//     4  squarer         sq = p_aa
//     5  constant        cm = G times b by the general multiplier
//     0  all five at once
//
// Two cover statements ask the solver to show a pair of nonzero inputs and an
// input whose inverse is not itself. VACUOUS = 1 plants a mistake on purpose:
// an assumption meant to keep a away from 0, written so that it forces a to 0.
// Every assertion then holds for the one input left and the proof passes, and
// only the covers, which cannot be reached, reveal it. BUG = 1 plants the fault
// of gf_mul_school.sv, which the equivalence check must find.
//
// FIELD picks the field, so that the runner never has to pass a 33-bit
// polynomial on a command line:
//
//     0  GF(2^4),  x^4 + x + 1                        G = 1001
//     1  GF(2^5),  x^5 + x^2 + 1                      G = 00010
//     2  GF(2^8),  x^8 + x^4 + x^3 + x + 1      (AES)  G = 02
//     3  GF(2^8),  x^8 + x^4 + x^3 + x^2 + 1  (RAID-6) G = 02
//     4  GF(2^16), x^16 + x^12 + x^3 + x + 1           G = 0002
//     5  GF(2^32), x^32 + x^7 + x^3 + x^2 + 1          G = 00000002
//
// GF(2^5) is there for the inverter: m - 1 is 3, 7, 15 and 31 in the other
// fields, all ones in binary, so only m = 5, with m - 1 = 100 in binary,
// reaches the steps of gf_inv.sv that double without adding one.
//
// From "Project: GF Arithmetic Library" in Error Correction Coding.
// Needs every other file of hdl/gf/. For formal tools only: it uses assume,
// assert and cover.

module gf_formal #(
    parameter int          FIELD   = 2,                    // which field, from the table above
    parameter int          CHECK   = 0,                    // which guarantee, from the table above
    parameter int          VACUOUS = 0,                    // 0 is the intended assumption; 1 plants a mistake
    parameter int          BUG     = 0,                    // passed to gf_mul_school.sv
    parameter int          M       = (FIELD == 0) ? 4 : (FIELD == 1) ? 5 : (FIELD <= 3) ? 8 :
                                     (FIELD == 4) ? 16 : 32,                     // derived from FIELD
    parameter logic [63:0] POLY    = (FIELD == 0) ? 64'h13 : (FIELD == 1) ? 64'h25 : (FIELD == 2) ? 64'h11B :
                                     (FIELD == 3) ? 64'h11D : (FIELD == 4) ? 64'h1100B :
                                     64'h10000008D,                              // derived from FIELD
    parameter logic [63:0] G       = (FIELD == 0) ? 64'h9 : 64'h2              // derived from FIELD
) (
    input logic [M-1:0] a,
    input logic [M-1:0] b
);

    logic [M-1:0] p_ab, p_ba, p_sch, p_aa, p_g, sq, cm, inv, chk;

    gf_mul        #(.M(M), .POLY(POLY))            u_ab  (.a(a),          .b(b),   .c(p_ab));
    gf_mul        #(.M(M), .POLY(POLY))            u_ba  (.a(b),          .b(a),   .c(p_ba));
    gf_mul_school #(.M(M), .POLY(POLY), .BUG(BUG)) u_sch (.a(a),          .b(b),   .c(p_sch));
    gf_mul        #(.M(M), .POLY(POLY))            u_aa  (.a(a),          .b(a),   .c(p_aa));
    gf_mul        #(.M(M), .POLY(POLY))            u_g   (.a(M'(G)),      .b(b),   .c(p_g));
    gf_sqr        #(.M(M), .POLY(POLY))            u_sqr (.a(a),                   .c(sq));
    gf_cmul       #(.M(M), .POLY(POLY), .G(G))     u_cm  (.b(b),                   .c(cm));
    gf_inv        #(.M(M), .POLY(POLY))            u_inv (.a(a),                   .c(inv));
    gf_mul        #(.M(M), .POLY(POLY))            u_chk (.a(a),          .b(inv), .c(chk));

    always_comb begin
        if (VACUOUS == 1) assume (a == '0);    // meant to be a != 0

        if (CHECK == 0 || CHECK == 1) assert (p_ab == p_sch);
        if (CHECK == 0 || CHECK == 2) assert (p_ab == p_ba);
        if (CHECK == 0 || CHECK == 3) assert (a == '0 ? inv == '0 : chk == M'(1));
        if (CHECK == 0 || CHECK == 4) assert (sq == p_aa);
        if (CHECK == 0 || CHECK == 5) assert (cm == p_g);

        cover (a != '0 && b != '0);
        cover (a != '0 && inv != a);
    end

endmodule
