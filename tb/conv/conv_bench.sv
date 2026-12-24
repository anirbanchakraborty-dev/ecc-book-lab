// conv_bench.sv
//
// Drives both encoders of hdl/conv/ with the same ticks, for the masks 5 and 7 and for 171 and 133,
// and compares every pair with the vectors that run_conv.py computes by multiplying and dividing
// polynomials. A vector is clear, valid, tail, message bit, last tick of a word, and the two pairs.
//
// From "Convolutional Encoders and Trellises" in Error Correction Coding.

module conv_bench;

    logic clk;
    initial begin
        clk = 0;
        forever #5 clk = ~clk;
    end

    int ticks[2], wrong_forward[2], wrong_recursive[2], wrong_end[2];
    logic [1:0] done = '0;

    for (genvar i = 0; i < 2; i++) begin : g_code
        localparam int         M  = i == 0 ? 2 : 6;
        localparam logic [M:0] G1 = (M + 1)'(i == 0 ? 'o5 : 'o171);
        localparam logic [M:0] G2 = (M + 1)'(i == 0 ? 'o7 : 'o133);

        logic         clear, valid, tail, message_bit, last;
        logic [1:0]   want_forward, want_recursive, got_forward, got_recursive;
        logic [M-1:0] state_forward, state_recursive;
        logic [8:0]   vectors[$];
        logic [8:0]   vector;
        int           file;

        conv_feedforward #(.M(M), .G1(G1), .G2(G2)) forward (
            .clk, .clear, .valid, .message_bit(message_bit && !tail), .pair(got_forward), .state(state_forward));
        conv_recursive #(.M(M), .G1(G1), .G2(G2)) back (
            .clk, .clear, .valid, .tail, .message_bit, .pair(got_recursive), .state(state_recursive));

        assign {clear, valid, tail, message_bit, last, want_forward, want_recursive} = vector;

        initial begin
            vector = 9'b1_0000_0000;
            file = $fopen(i == 0 ? "small.hex" : "large.hex", "r");
            while ($fscanf(file, "%h", vector) == 1) vectors.push_back(vector);
            $fclose(file);
            foreach (vectors[n]) begin
                @(negedge clk);
                vector = vectors[n];
                #1;
                if (valid) begin
                    ticks[i]++;
                    if (got_forward != want_forward) wrong_forward[i]++;
                    if (got_recursive != want_recursive) wrong_recursive[i]++;
                end
                if (last) begin
                    @(posedge clk);
                    #1;
                    if (state_forward != 0 || state_recursive != 0) wrong_end[i]++;
                end
            end
            done[i] = 1;
        end
    end

    initial begin
        wait (&done);
        for (int i = 0; i < 2; i++) begin
            $display("ticks_%0d %0d", i, ticks[i]);
            $display("wrong_forward_%0d %0d", i, wrong_forward[i]);
            $display("wrong_recursive_%0d %0d", i, wrong_recursive[i]);
            $display("wrong_end_%0d %0d", i, wrong_end[i]);
        end
        $finish;
    end

endmodule
