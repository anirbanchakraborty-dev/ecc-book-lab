// gf_bench.sv
//
// Self-checking bench for the GF(2^m) library of hdl/gf/. It runs in one of
// two modes, chosen by the parameter SELF.
//
// SELF = 0, the exhaustive mode, for m small enough to list every answer. The
// reference model tb/gf/gf_model.py writes four files of hex words, read here
// with $readmemh and named on the command line:
//
//     +mul=<file>   word a*2^m + b is a times b, for all 2^(2m) pairs
//     +sqr=<file>   word a is a squared, for all 2^m elements
//     +cmul=<file>  word b is G times b, for all 2^m elements
//     +inv=<file>   word a is the inverse of a, with 0 at address 0
//
// The bench drives every pair into both multipliers, gf_mul.sv and
// gf_mul_school.sv, and every element into the squarer, the constant
// multiplier and the inverter, and counts each output that differs from the
// file.
//
// SELF = 1, the sampled mode, for m too large to list. It sweeps SLICE values
// of a against BSPAN values of b, spread over the field by multiplying the loop
// counters by odd constants, counts the pairs where the two multipliers
// disagree, and for each a checks that a times inv(a) is 1, with no file at
// all. It exists to time the simulator on a wide field.
//
// The last line printed starts with RESULT and is read by tb/gf/run_gf.py.
//
// From "Project: GF Arithmetic Library" in Error Correction Coding.
// Needs every file of hdl/gf/. Simulation only: build with verilator --binary --timing.

module gf_bench #(
    parameter int          M     = 8,
    parameter logic [63:0] POLY  = 64'h11B,
    parameter logic [63:0] G     = 64'h02,
    parameter int          BUG   = 0,         // passed to gf_mul_school.sv
    parameter int          SELF  = 0,         // 0: against the files; 1: sampled, no files
    parameter int          SLICE = 1,         // SELF = 1: how many values of a to sweep
    parameter int          BSPAN = 1          // SELF = 1: how many values of b for each a
);

    localparam int NMUL = (SELF == 0) ? (1 << (2 * M)) : 1;
    localparam int NONE = (SELF == 0) ? (1 << M) : 1;

    logic [M-1:0] a, b;
    logic [M-1:0] p_mat, p_sch, sq, cm, inv, chk;

    gf_mul        #(.M(M), .POLY(POLY))           u_mat  (.a(a), .b(b),   .c(p_mat));
    gf_mul_school #(.M(M), .POLY(POLY), .BUG(BUG)) u_sch (.a(a), .b(b),   .c(p_sch));
    gf_sqr        #(.M(M), .POLY(POLY))           u_sqr  (.a(a),          .c(sq));
    gf_cmul       #(.M(M), .POLY(POLY), .G(G))    u_cmul (.b(b),          .c(cm));
    gf_inv        #(.M(M), .POLY(POLY))           u_inv  (.a(a),          .c(inv));
    gf_mul        #(.M(M), .POLY(POLY))           u_chk  (.a(a), .b(inv), .c(chk));

    logic [M-1:0] exp_mul  [NMUL];
    logic [M-1:0] exp_sqr  [NONE];
    logic [M-1:0] exp_cmul [NONE];
    logic [M-1:0] exp_inv  [NONE];

    longint pairs, elems, bad_mat, bad_sch, bad_sqr, bad_cmul, bad_inv, bad_chk;
    string  f_mul, f_sqr, f_cmul, f_inv;

    initial begin
        pairs = 0; elems = 0;
        bad_mat = 0; bad_sch = 0; bad_sqr = 0; bad_cmul = 0; bad_inv = 0; bad_chk = 0;
        if (SELF == 0) begin
            if (!$value$plusargs("mul=%s", f_mul) || !$value$plusargs("sqr=%s", f_sqr) ||
                !$value$plusargs("cmul=%s", f_cmul) || !$value$plusargs("inv=%s", f_inv))
                $fatal(1, "name the four vector files with +mul= +sqr= +cmul= +inv=");
            $readmemh(f_mul, exp_mul);
            $readmemh(f_sqr, exp_sqr);
            $readmemh(f_cmul, exp_cmul);
            $readmemh(f_inv, exp_inv);
            for (int i = 0; i < NMUL; i++) begin
                a = M'(i >> M);
                b = M'(i);
                #1;
                pairs++;
                if (p_mat !== exp_mul[i]) bad_mat++;
                if (p_sch !== exp_mul[i]) bad_sch++;
            end
            for (int i = 0; i < NONE; i++) begin
                a = M'(i);
                b = M'(i);
                #1;
                elems++;
                if (sq !== exp_sqr[i]) bad_sqr++;
                if (cm !== exp_cmul[i]) bad_cmul++;
                if (inv !== exp_inv[i]) bad_inv++;
                if (i != 0 && chk !== M'(1)) bad_chk++;
            end
        end else begin
            for (longint i = 0; i < longint'(SLICE); i++) begin
                a = M'(i * 64'h9E3779B97F4A7C15);
                for (longint j = 0; j < longint'(BSPAN); j++) begin
                    b = M'(j * 64'hD1B54A32D192ED03);
                    #1;
                    pairs++;
                    if (p_mat !== p_sch) bad_sch++;
                end
                elems++;
                if (a != '0 && chk !== M'(1)) bad_chk++;
            end
        end
        $display("RESULT m=%0d poly=%0h pairs=%0d elems=%0d mul_matrix_bad=%0d mul_school_bad=%0d sqr_bad=%0d cmul_bad=%0d inv_bad=%0d inv_check_bad=%0d",
                 M, POLY, pairs, elems, bad_mat, bad_sch, bad_sqr, bad_cmul, bad_inv, bad_chk);
        $finish;
    end

endmodule
