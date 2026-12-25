// space_bench.sv
//
// The bench of one point of the grid of "Lab: Viterbi Design Space" in Error Correction Coding.
// run_space.py writes the vectors from its Python model, compiles this file with Verilator for the
// parameters of the point and reads the result lines. It holds three circuits: viterbi_decoder with
// one tick per clock, and viterbi_decoder4 with the tree and with six differences at once. Each vector
// holds the inputs of one clock and the outputs that must stand after it. out_valid and out_last are
// compared after every clock, and the message bits where out_valid must be 1.

module space_bench #(
    parameter int M     = 6,
    parameter int G1    = 'o171,
    parameter int G2    = 'o133,
    parameter int Q     = 4,
    parameter int W     = 8,
    parameter int DEPTH = 64,
    parameter int ONE   = 1,
    parameter int TWO   = 1
);

  logic clk = 1'b0;

  task automatic tick();
    #1 clk = 1'b1;
    #1 clk = 1'b0;
  endtask

  logic                reset, valid, last, valid_want, last_want, message_want;
  logic                out_valid, out_last, message;
  logic signed [Q-1:0] y1, y2;
  viterbi_decoder #(.M(M), .G1(G1), .G2(G2), .Q(Q), .W(W), .DEPTH(DEPTH)) u_one (
      .clk, .reset, .valid, .last, .y1, .y2, .out_valid, .out_last, .message);

  logic                reset4, valid4, last4, valid4_want, last4_want, a_want, b_want;
  logic signed [Q-1:0] y1a, y2a, y1b, y2b;
  logic [1:0]          out_valid4, out_last4, message_a, message_b;
  for (genvar p = 0; p < 2; p++) begin : g_form
    viterbi_decoder4 #(.M(M), .G1(G1), .G2(G2), .Q(Q), .W(W), .DEPTH(DEPTH), .PARALLEL(p)) u_two (
        .clk, .reset(reset4), .valid(valid4), .last(last4), .y1a, .y2a, .y1b, .y2b,
        .out_valid(out_valid4[p]), .out_last(out_last4[p]), .message_a(message_a[p]), .message_b(message_b[p]));
  end

  logic [2*Q+5:0] one_rows[ONE];
  logic [4*Q+6:0] two_rows[TWO];
  int one_time = 0, one_bits = 0;
  int two_time[2] = '{0, 0}, two_bits[2] = '{0, 0};

  initial begin
    $readmemh("one.hex", one_rows);
    $readmemh("two.hex", two_rows);
    {reset4, valid4, last4} = 3'b100;
    foreach (one_rows[i]) begin
      {reset, valid, last, y1, y2, valid_want, last_want, message_want} = one_rows[i];
      tick();
      one_time += int'(out_valid !== valid_want || out_last !== last_want);
      one_bits += int'(valid_want && message !== message_want);
    end
    foreach (two_rows[i]) begin
      {reset4, valid4, last4, y1a, y2a, y1b, y2b, valid4_want, last4_want, a_want, b_want} = two_rows[i];
      tick();
      for (int p = 0; p < 2; p++) begin
        two_time[p] += int'(out_valid4[p] !== valid4_want || out_last4[p] !== last4_want);
        two_bits[p] += int'(valid4_want && {message_a[p], message_b[p]} !== {a_want, b_want});
      end
    end
    $display("one_time %0d", one_time);
    $display("one_bits %0d", one_bits);
    $display("tree_time %0d", two_time[0]);
    $display("tree_bits %0d", two_bits[0]);
    $display("six_time %0d", two_time[1]);
    $display("six_bits %0d", two_bits[1]);
    $finish;
  end

endmodule
