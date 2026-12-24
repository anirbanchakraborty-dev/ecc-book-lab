// crc_bench.sv
//
// Drives one generated CRC module with the beats in a file and compares every
// CRC it gives with the one the file expects. The files are written by
// run_crc.py, so the expected values come from the bitwise model, from zlib or
// from a published frame, never from the generator's equations.
//
//   +beats=FILE    one beat a line, hexadecimal: {last, empty, data}
//   +wants=FILE    one CRC a line, one line a message
//   +nb=N +nw=N    how many lines each file has
//   +gaps=0        a beat on every clock, so messages follow one another directly
//   +gaps=1        a beat or a pause on each clock, at random
//
// An answer that comes at the wrong clock is caught too: the bench knows the
// latency, and crc_valid must be high exactly that long after each last beat.
//
// From "Project: Parallel CRC Generator" in Error Correction Coding.

module crc_bench #(
    parameter int R       = 32,
    parameter int BITS    = 64,
    parameter int EW      = 3,
    parameter int LATENCY = 4
);

    logic            clk, rst_n = 1'b0, valid = 1'b0, last = 1'b0;
    logic [EW-1:0]   empty = '0;
    logic [BITS-1:0] data = '0;
    logic            crc_valid;
    logic [R-1:0]    crc;

    `MODULE dut (.clk, .rst_n, .valid, .last, .empty, .data, .crc_valid, .crc);

    initial begin
        clk = 1'b0;
        forever #5 clk = ~clk;
    end

    logic [EW+BITS:0] beats [];
    logic [R-1:0]     wants [];
    logic [LATENCY-1:0] due;
    int nb, nw, gaps, seen, wrong, late, clocks;
    string beats_file, wants_file;

    always @(posedge clk) begin
        if (!rst_n) begin
            due    <= '0;
            {seen, wrong, late, clocks} <= '0;
        end else begin
            clocks <= clocks + 1;
            due    <= LATENCY'({due, valid && last});
            if (crc_valid != due[LATENCY-1]) late <= late + 1;
            if (crc_valid) begin
                if (seen >= nw || crc != wants[seen]) wrong <= wrong + 1;
                seen <= seen + 1;
            end
        end
    end

    initial begin
        if (!$value$plusargs("beats=%s", beats_file) || !$value$plusargs("wants=%s", wants_file)
            || !$value$plusargs("nb=%d", nb) || !$value$plusargs("nw=%d", nw)
            || !$value$plusargs("gaps=%d", gaps)) $fatal(1, "missing plusargs");
        beats = new[nb];
        wants = new[nw];
        $readmemh(beats_file, beats);
        $readmemh(wants_file, wants);
        repeat (3) @(negedge clk);
        rst_n = 1'b1;
        for (int i = 0; i < nb; i++) begin
            @(negedge clk);
            while (gaps != 0 && $urandom_range(1) == 0) begin
                valid = 1'b0;
                {last, empty} = '1;               // a pause carries rubbish
                @(negedge clk);
            end
            valid = 1'b1;
            {last, empty, data} = beats[i];
        end
        @(negedge clk);
        valid = 1'b0;
        repeat (LATENCY + 4) @(negedge clk);
        $display("RESULT messages=%0d beats=%0d answers=%0d mismatches=%0d mistimed=%0d clocks=%0d",
                 nw, nb, seen, wrong, late, clocks);
        $finish;
    end

endmodule
