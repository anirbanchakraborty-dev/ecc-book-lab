// chase_bench.sv
//
// Compares the Chase decoder and its hard decoder with vectors that run_chase.py
// computes with chase_model.py. The files are read from the working folder.
//
//     hard.hex   one line per syndrome, 0 to 2047:
//                found, number of errors (2 bits), two labels, the smaller first
//     words.hex  one line per word:
//                idle clocks before it (8 bits), 32 received values, the first in
//                the highest bits, 32 decided bits in the same order, ok
//
// The five outputs are compared in every clock, so a word that comes at the wrong
// time counts as wrong. In idle clocks the input carries changing values.
//
// From "Project: A Chase Decoder" in Error Correction Coding.

module chase_bench #(
    parameter int P     = 3,
    parameter int WORDS = 100
);
    localparam int LATENCY = 38 + (1 << P);

    logic clk = 1'b0;
    logic rst = 1'b1;

    logic [12:0]  hard_v [2048];
    logic [200:0] word_v [WORDS];

    logic [10:0] h_syndrome = '0;
    logic        h_found, h_flip1, h_flip2;
    logic [4:0]  h_x1, h_x2, low, high;
    logic [12:0] h_got;

    two_error_decoder u_hard (
        .clk, .syndrome(h_syndrome), .found(h_found), .flip1(h_flip1), .flip2(h_flip2),
        .x1(h_x1), .x2(h_x2));

    logic              in_first = 1'b0;
    logic signed [4:0] in_value = '0;
    logic              out_valid, out_first, out_last, out_bit, out_ok;

    chase_decoder #(.P(P)) dut (.*);

    int now = 0;                  // clocks since the start
    int start [WORDS + 8];        // clock of the first value of each word
    int which [WORDS + 8];        // line of words.hex
    int sent = 0, next_out = 0;
    int wrong_hard = 0, wrong_clocks = 0, wrong_flags = 0, wrong_bits = 0, wrong_ok = 0;

    // Compares the outputs of this clock, then moves to the next one.
    task automatic clock();
        int at;
        logic busy;
        #1;
        busy = 1'b0;
        at   = 0;
        if (next_out < sent) begin
            at   = now - start[next_out] - LATENCY;
            busy = (at >= 0);
        end
        if (out_valid != busy) wrong_clocks++;
        if (busy) begin
            if (out_first != (at == 0) || out_last != (at == 31)) wrong_flags++;
            if (out_bit != word_v[which[next_out]][32 - at]) wrong_bits++;
            if (out_ok != word_v[which[next_out]][0]) wrong_ok++;
            if (at == 31) next_out++;
        end
        clk = 1'b1;
        #1 clk = 1'b0;
        now++;
    endtask

    task automatic idle(input int clocks);
        repeat (clocks) begin
            in_first = 1'b0;
            in_value = 5'(now * 11 + 3);
            clock();
        end
    endtask

    // Sends the first `count` values of a word. A word that is cut short by a
    // reset is not entered in the list of words to come.
    task automatic send(input int line, input int count);
        if (count == 32) begin
            start[sent] = now;
            which[sent] = line;
            sent++;
        end
        for (int i = 0; i < count; i++) begin
            in_first = (i == 0);
            in_value = word_v[line][192 - 5 * i -: 5];
            clock();
        end
    endtask

    task automatic reset_after(input int clocks);
        // The word is started and the reset comes `clocks` clocks later.
        if (clocks < 32) send(0, clocks);
        else begin
            send(0, 32);
            sent--;
            // Before the reset the word may already be leaving, so it is not
            // compared until the reset has passed.
            repeat (clocks - 32) begin
                in_first = 1'b0;
                #1 clk = 1'b1;
                #1 clk = 1'b0;
                now++;
            end
        end
        rst = 1'b1;
        in_first = 1'b0;
        #1 clk = 1'b1;
        #1 clk = 1'b0;
        now++;
        rst = 1'b0;
        idle(120);
        send(0, 32);
        idle(120);
    endtask

    initial begin
        $readmemh("hard.hex", hard_v);
        $readmemh("words.hex", word_v);

        repeat (2) begin
            #1 clk = 1'b1;
            #1 clk = 1'b0;
        end
        rst = 1'b0;

        for (int s = 0; s < 2048 + 2; s++) begin
            h_syndrome = 11'(s);
            #1;
            if (s >= 2) begin
                low  = (h_x1 < h_x2) ? h_x1 : h_x2;
                high = (h_x1 < h_x2) ? h_x2 : h_x1;
                h_got = '0;
                h_got[12] = h_found;
                if (h_found) begin
                    if (h_flip1 && h_flip2) h_got[11:0] = {2'd2, low, high};
                    else if (h_flip2)       h_got[11:0] = {2'd1, 5'd0, h_x2};
                    else if (h_flip1)       h_got[11:0] = {2'd1, 5'd0, h_x1};
                end
                if (h_got != hard_v[s - 2]) wrong_hard++;
            end
            clk = 1'b1;
            #1 clk = 1'b0;
        end

        for (int w = 0; w < WORDS; w++) begin
            idle(int'(word_v[w][200:193]));
            send(w, 32);
        end
        idle(120);

        reset_after(10);
        reset_after(36);
        reset_after(60);

        $display("syndromes 2048 wrong_hard %0d", wrong_hard);
        $display("words %0d finished %0d clocks %0d", sent, next_out, now);
        $display("wrong_clocks %0d wrong_flags %0d wrong_bits %0d wrong_ok %0d",
                 wrong_clocks, wrong_flags, wrong_bits, wrong_ok);
        $finish;
    end
endmodule
