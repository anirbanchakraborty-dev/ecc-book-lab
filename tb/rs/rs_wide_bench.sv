// rs_wide_bench.sv
//
// Bench for rs_wide_decoder.sv, driven by a file. Each line of the file is one
// clock: 96 bits in hexadecimal, with the inputs of that clock and the outputs
// that the decoder must show in the same clock.
//
//     95 rst        94 in_valid   93 in_first   92 in_last
//     91 out_valid  90 out_first  89 out_last   88 out_ok   87:80 out_count
//     79:40 in_data, lane l in the byte 40 + 8l
//     39:0  out_data, lane l in the byte 8l
//
// Inputs change at the falling edge and outputs are compared shortly after it, so
// every register has settled. The bench counts what it sees and prints one line.
// run_rs_space.py writes the file and reads that line.
//
// From "Lab: Decoder Design Space" in Error Correction Coding.

module rs_wide_bench #(
    parameter int          M    = 4,
    parameter logic [63:0] POLY = 64'h13,
    parameter int          N    = 15,
    parameter int          T    = 2,
    parameter int          B    = 1,
    parameter int          P    = 7,
    parameter int          W    = 1,
    parameter int          CUT  = 0,
    parameter int          FAST = 0
);

    logic        clk;
    logic [95:0] line;
    initial begin
        clk = 1'b1;
        forever #5 clk = !clk;
    end

    logic [W-1:0][M-1:0] in_data, out_data;
    logic                out_valid, out_first, out_last, out_ok;
    logic [$clog2(T+1)-1:0] out_count;
    logic [39:0]         seen;

    always_comb begin
        seen = '0;
        for (int l = 0; l < W; l++) begin
            in_data[l]        = line[40 + 8 * l +: M];
            seen[8 * l +: M]  = out_data[l];
        end
    end

    rs_wide_decoder #(.M(M), .POLY(POLY), .N(N), .T(T), .B(B), .P(P), .W(W),
                      .CUT(16'(CUT)), .FAST(FAST)) dut (
        .clk, .rst(line[95]), .in_valid(line[94]), .in_first(line[93]), .in_last(line[92]),
        .in_data, .out_valid, .out_first, .out_last, .out_data, .out_ok, .out_count);

    int    fd, clocks = 0, rows = 0, words = 0, corrected = 0;
    int    frame = 0, mark = 0, verdict = 0, data = 0;
    int    first_in = -1, first_out = -1;
    string name;

    initial begin
        if ($value$plusargs("stimulus=%s", name)) fd = $fopen(name, "r");
        line = {1'b1, 95'b0};                 // two clocks of reset first
        repeat (2) @(negedge clk);
        while ($fscanf(fd, "%h", line) == 1) begin
            #4;
            if (line[94] && first_in < 0) first_in = clocks;
            if (out_valid && first_out < 0) first_out = clocks;
            if (out_valid != line[91]) frame++;
            else if (out_valid) begin
                rows++;
                if (out_first) words++;
                if (out_first && out_ok) corrected++;
                if ({out_first, out_last} != line[90:89]) mark++;
                if (out_ok != line[88] || 8'(out_count) != line[87:80]) verdict++;
                if (seen != line[39:0]) data++;
            end
            clocks++;
            @(negedge clk);
        end
        $display("RESULT clocks=%0d rows=%0d words=%0d corrected=%0d frame=%0d mark=%0d verdict=%0d data=%0d first_in=%0d first_out=%0d",
                 clocks, rows, words, corrected, frame, mark, verdict, data, first_in, first_out);
        $finish;
    end

endmodule
