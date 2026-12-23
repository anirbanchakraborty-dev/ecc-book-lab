// gf_lab_bench.sv
//
// Bench for the two multipliers that "Lab: Area and Delay of GF Multipliers"
// adds to the GF(2^m) library, gf_mul_kara.sv and gf_mul_digit.sv. Each product
// is compared with a shift-and-add multiplier written here, which uses nothing
// from hdl/gf. With FULL = 1 every pair of operands is tried, otherwise PAIRS
// random pairs. After each product the bench waits one more clock and checks
// that the digit-serial result holds.
//
// REF is the polynomial the bench itself reduces by. It equals POLY except in
// the run that plants a fault.
//
// Prints one line: RESULT pairs=<n> kara=<wrong> digit=<wrong> clocks=<wrong>
//
// From "Lab: Area and Delay of GF Multipliers" in Error Correction Coding.

module gf_lab_bench #(
    parameter int          M     = 8,
    parameter logic [63:0] POLY  = 64'h11D,
    parameter logic [63:0] REF   = POLY,
    parameter int          D     = 2,
    parameter bit          FULL  = 1'b1,
    parameter int          PAIRS = 100000
);

    logic         clk = 1'b0;
    logic         start = 1'b0;
    logic         done;
    logic [M-1:0] a, b, c_kara, c_digit, want;
    int           n, total, clocks;
    int           bad_kara = 0, bad_digit = 0, bad_clocks = 0;

    always #5 clk = ~clk;

    gf_mul_kara  #(.M(M), .POLY(POLY))        u_kara  (.a(a), .b(b), .c(c_kara));
    gf_mul_digit #(.M(M), .POLY(POLY), .D(D)) u_digit (.clk(clk), .start(start), .a(a), .b(b),
                                                       .c(c_digit), .done(done));

    // Horner's rule from the top bit of y, one shift and one addition per bit.
    function automatic logic [M-1:0] shift_add(logic [M-1:0] x, logic [M-1:0] y);
        logic [M:0] r;
        r = '0;
        for (int i = M - 1; i >= 0; i--) begin
            r = r << 1;
            if (r[M]) r = r ^ REF[M:0];
            if (y[i]) r = r ^ {1'b0, x};
        end
        return r[M-1:0];
    endfunction

    initial begin
        total = FULL ? (1 << (2 * M)) : PAIRS;
        for (n = 0; n < total; n++) begin
            if (FULL) {a, b} = (2 * M)'(n);
            else begin
                a = M'($urandom());
                b = M'($urandom());
            end
            want  = shift_add(a, b);
            start = 1'b1;
            @(posedge clk);
            #1 start = 1'b0;
            clocks = 1;
            while (!done && clocks <= M + 2) begin
                @(posedge clk);
                #1 clocks++;
            end
            if (c_kara !== want)       bad_kara++;
            if (clocks != M / D + 1)   bad_clocks++;
            @(posedge clk);
            #1 if (c_digit !== want)   bad_digit++;
        end
        $display("RESULT pairs=%0d kara=%0d digit=%0d clocks=%0d", total, bad_kara, bad_digit, bad_clocks);
        $finish;
    end

endmodule
