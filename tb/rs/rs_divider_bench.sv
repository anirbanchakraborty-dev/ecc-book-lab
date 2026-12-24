// rs_divider_bench.sv
//
// Bench for one register placement of rs_divider.sv over bytes. The file holds
// the 65,536 quotients high / odd of GF(256) in the order high, odd, with 0 for
// odd = 0. A new pair enters in every clock, and the answer is compared after as
// many clocks as CUT has ones.
//
// From "Lab: Decoder Design Space" in Error Correction Coding.

module rs_divider_bench #(
    parameter int CUT = 0
);

    localparam int LATE = $countones(CUT);

    logic        clk;
    logic [15:0] pair;
    logic [7:0]  value;
    logic [7:0]  want [65536];
    initial begin
        clk = 1'b1;
        forever #5 clk = !clk;
    end

    rs_divider #(.M(8), .POLY(64'h11D), .CUT(16'(CUT))) dut (
        .clk, .high(pair[15:8]), .odd(pair[7:0]), .value);

    int    wrong = 0, compared = 0;
    string name;

    initial begin
        if ($value$plusargs("stimulus=%s", name)) $readmemh(name, want);
        @(negedge clk);
        for (int i = 0; i < 65536 + LATE; i++) begin
            pair = 16'(i);
            #4;
            if (i >= LATE) begin
                compared++;
                if (value != want[i - LATE]) wrong++;
            end
            @(negedge clk);
        end
        $display("RESULT compared=%0d wrong=%0d", compared, wrong);
        $finish;
    end

endmodule
