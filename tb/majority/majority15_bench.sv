// majority15_bench.sv
//
// Self-checking testbench of the three (15,7) decoders in hdl/majority.
//
// It drives every one of the 128 codewords with every pattern of up to two
// errors, 121 patterns, and counts the outputs that differ from the codeword.
// It then drives every codeword with every one of the 455 patterns of three
// errors and counts how many each decoder still brings back to the codeword.
//
// The codewords are the multiples of the generator polynomial, so the bench does
// not take them from the checks that the majority decoders use.

module majority15_bench;

    localparam logic [14:0] G = 15'h1D1;   // x^8 + x^7 + x^6 + x^4 + 1

    logic        clk;
    logic        load;
    logic [14:0] word, par, ser, tab;

    majority15_parallel u_par (.word(word), .fixed(par));
    majority15_serial   u_ser (.clk(clk), .load(load), .word(word), .state(ser));
    table15_parallel    u_tab (.word(word), .fixed(tab));

    int words, triples;
    int bad_par, bad_ser, bad_tab;
    int got_par, got_ser, got_tab;

    function automatic logic [14:0] codeword(input int m);
        logic [14:0] c;
        c = '0;
        for (int b = 0; b < 7; b++) if (m[b]) c ^= G << b;
        return c;
    endfunction

    task automatic tick();
        #1 clk = 1'b1;
        #1 clk = 1'b0;
    endtask

    task automatic drive(input logic [14:0] sent, input logic [14:0] errors);
        word = sent ^ errors;
        load = 1'b1;
        tick();
        load = 1'b0;
        repeat (15) tick();
        #1;
    endtask

    initial begin
        clk = 1'b0;
        load = 1'b0;
        word = '0;
        words = 0;   triples = 0;
        bad_par = 0; bad_ser = 0; bad_tab = 0;
        got_par = 0; got_ser = 0; got_tab = 0;
        for (int m = 0; m < 128; m++) begin
            for (int e = 0; e < 32768; e++) begin
                if ($countones(e) <= 2) begin
                    drive(codeword(m), 15'(e));
                    words++;
                    if (par !== codeword(m)) bad_par++;
                    if (ser !== codeword(m)) bad_ser++;
                    if (tab !== codeword(m)) bad_tab++;
                end else if ($countones(e) == 3) begin
                    drive(codeword(m), 15'(e));
                    triples++;
                    if (par === codeword(m)) got_par++;
                    if (ser === codeword(m)) got_ser++;
                    if (tab === codeword(m)) got_tab++;
                end
            end
        end
        $display("words %0d wrong_parallel %0d wrong_serial %0d wrong_table %0d", words, bad_par, bad_ser, bad_tab);
        $display("triples %0d right_parallel %0d right_serial %0d right_table %0d", triples, got_par, got_ser, got_tab);
        $finish;
    end

endmodule
