// rs_bench.sv
//
// Drives rs_decoder from a file and compares its outputs in every clock. Each
// line of the file is one clock, eight hex digits written by run_rs.py from the
// Python model in rs_model.py:
//
//     31 rst   30 in_valid   29 in_first   28 in_last   27:20 in_data
//     19 out_valid   18 out_first   17 out_last   16 out_ok
//     15:8 out_count   7:0 out_data          the outputs due in that clock
//
// Inputs change at the falling edge. The outputs are read just before the
// rising edge, so an answer that is right but one clock early or late counts as
// an error. The kinds of error are counted apart: a clock with out_valid wrong
// (frame), a wrong first or last mark (mark), a wrong verdict or number of
// changes (verdict), and a wrong symbol (data).
//
// +trace prints the registers of the units in every clock, for the small code.
//
// From "Project: A Reed-Solomon Decoder" in Error Correction Coding.

module rs_bench;

    parameter int          M    = 4;
    parameter logic [63:0] POLY = 64'h13;
    parameter int          N    = 15;
    parameter int          T    = 2;
    parameter int          B    = 1;
    parameter int          P    = 7;

    logic clk;
    initial begin
        clk = 1'b0;
        forever #5 clk = ~clk;
    end

    logic [31:0] line = '0;
    logic                   out_valid, out_first, out_last, out_ok;
    logic [M-1:0]           out_data;
    logic [$clog2(T+1)-1:0] out_count;

    rs_decoder #(.M(M), .POLY(POLY), .N(N), .T(T), .B(B), .P(P)) dut (
        .clk, .rst(line[31]), .in_valid(line[30]), .in_first(line[29]),
        .in_last(line[28]), .in_data(line[20 +: M]),
        .out_valid, .out_first, .out_last, .out_data, .out_ok, .out_count);

    int    fd, clocks = 0, symbols = 0, words = 0, corrected = 0;
    int    frame = 0, mark = 0, verdict = 0, data = 0;
    int    first_in = -1, first_out = -1;
    logic  trace;
    string name;

    initial begin
        if ($value$plusargs("stimulus=%s", name)) fd = $fopen(name, "r");
        trace = $test$plusargs("trace") != 0;
        line = 32'h8000_0000;                 // two clocks of reset first
        repeat (2) @(negedge clk);
        while ($fscanf(fd, "%h", line) == 1) begin
            #4;
            if (line[30] && first_in < 0) first_in = clocks;
            if (out_valid && first_out < 0) first_out = clocks;
            if (out_valid != line[19]) frame++;
            else if (out_valid) begin
                symbols++;
                if (out_first) words++;
                if (out_first && out_ok) corrected++;
                if ({out_first, out_last} != line[18:17]) mark++;
                if (out_ok != line[16] || 8'(out_count) != line[15:8]) verdict++;
                if (8'(out_data) != line[7:0]) data++;
            end
            if (trace)
                $display("TRACE %0d in %b %h syn %h solver %b %h %h g %h k %0d search %b %0d l %h h %h stage %b %0d %b %h out %b %h %b",
                         clocks, line[30], line[20 +: M], dut.synd,
                         dut.u_solver.busy, dut.u_solver.delta, dut.u_solver.theta,
                         dut.u_solver.gamma, dut.k,
                         dut.u_search.run, dut.u_search.at, dut.u_search.lterm,
                         dut.u_search.hterm, dut.u_search.tested, dut.pos,
                         dut.found, dut.value, out_valid, out_data, out_ok);
            clocks++;
            @(negedge clk);
        end
        $display("RESULT clocks=%0d symbols=%0d words=%0d corrected=%0d frame=%0d mark=%0d verdict=%0d data=%0d first_in=%0d first_out=%0d",
                 clocks, symbols, words, corrected, frame, mark, verdict, data, first_in, first_out);
        $finish;
    end

endmodule
