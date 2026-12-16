// gf_pkg.sv
//
// Elaboration-time helpers for the GF(2^m) library of "Project: GF Arithmetic
// Library" in Error Correction Coding. An element of GF(2^m) is held as an
// m-bit vector whose bit i is the coefficient of x^i, in the polynomial basis
// 1, x, x^2, ..., x^(m-1). The field polynomial p(x) of degree m is held as an
// integer whose bit k is the coefficient of x^k, so x^4 + x + 1 is 'h13, the
// AES polynomial x^8 + x^4 + x^3 + x + 1 is 'h11B and the RAID-6 polynomial
// x^8 + x^4 + x^3 + x^2 + 1 is 'h11D.
//
// Nothing here becomes hardware. The functions run while a tool elaborates a
// module, to work out the fixed columns of a squarer, of a constant multiplier
// and of the reduction step, so every module of the library takes m and p(x)
// as parameters and builds its own wiring from them. They work for any m from
// 2 to 32.
//
// From "Project: GF Arithmetic Library" in Error Correction Coding.

package gf_pkg;

    // v times x, reduced modulo p(x): shift up one place, and when the shifted
    // value reaches degree m, add p(x), which clears that bit.
    function automatic logic [63:0] times_x(logic [63:0] v, int m, logic [63:0] poly);
        logic [63:0] r;
        r = v << 1;
        if (((r >> m) & 64'd1) != 64'd0) r = r ^ poly;
        times_x = r;
    endfunction

    // g times x^j, reduced modulo p(x): column j of the multiplication matrix of g.
    function automatic logic [63:0] times_x_pow(logic [63:0] g, int j, int m, logic [63:0] poly);
        logic [63:0] r;
        r = g;
        for (int i = 0; i < j; i++) r = times_x(r, m, poly);
        times_x_pow = r;
    endfunction

endpackage
