// decoder_bench.sv
//
// The bench of the complete decoder of "Project: A Viterbi Decoder" in Error Correction Coding.
// run_decoder.py writes the vectors from its Python model, compiles this file with Verilator and reads
// the result lines. Each vector holds the inputs of one clock and the outputs that must stand after
// it. out_valid and out_last are compared after every clock, and message where out_valid must be 1.

module decoder_bench;

  `include "lengths.svh"

  logic clk = 1'b0;

  task automatic tick();
    #1 clk = 1'b1;
    #1 clk = 1'b0;
  endtask

  // the code 5/7 with values of 3 bits, metrics of 5 bits and groups of 5 ticks
  logic              s_reset, s_valid, s_last, s_out_valid, s_out_last, s_message;
  logic              s_valid_want, s_last_want, s_message_want;
  logic signed [2:0] s_y1, s_y2;
  viterbi_decoder #(.M(2), .G1('o5), .G2('o7), .Q(3), .W(5), .DEPTH(5)) u_small (
      .clk, .reset(s_reset), .valid(s_valid), .last(s_last), .y1(s_y1), .y2(s_y2),
      .out_valid(s_out_valid), .out_last(s_out_last), .message(s_message));

  // the decoder of the chapter, with the parameters it has by default
  logic              l_reset, l_valid, l_last, l_out_valid, l_out_last, l_message;
  logic              l_valid_want, l_last_want, l_message_want;
  logic signed [3:0] l_y1, l_y2;
  viterbi_decoder u_large (
      .clk, .reset(l_reset), .valid(l_valid), .last(l_last), .y1(l_y1), .y2(l_y2),
      .out_valid(l_out_valid), .out_last(l_out_last), .message(l_message));

  logic [11:0] small_rows[SMALL];
  logic [13:0] large_rows[LARGE];
  logic [13:0] link_rows[LINK];
  int small_time = 0, small_bits = 0, large_time = 0, large_bits = 0, link_time = 0, link_bits = 0;

  initial begin
    $readmemh("small.hex", small_rows);
    $readmemh("large.hex", large_rows);
    $readmemh("link.hex", link_rows);
    foreach (small_rows[i]) begin
      {s_reset, s_valid, s_last, s_y1, s_y2, s_valid_want, s_last_want, s_message_want} = small_rows[i];
      tick();
      small_time += int'(s_out_valid !== s_valid_want || s_out_last !== s_last_want);
      small_bits += int'(s_valid_want && s_message !== s_message_want);
    end
    foreach (large_rows[i]) begin
      {l_reset, l_valid, l_last, l_y1, l_y2, l_valid_want, l_last_want, l_message_want} = large_rows[i];
      tick();
      large_time += int'(l_out_valid !== l_valid_want || l_out_last !== l_last_want);
      large_bits += int'(l_valid_want && l_message !== l_message_want);
    end
    foreach (link_rows[i]) begin
      {l_reset, l_valid, l_last, l_y1, l_y2, l_valid_want, l_last_want, l_message_want} = link_rows[i];
      tick();
      link_time += int'(l_out_valid !== l_valid_want || l_out_last !== l_last_want);
      link_bits += int'(l_valid_want && l_message !== l_message_want);
    end
    $display("small_time %0d", small_time);
    $display("small_bits %0d", small_bits);
    $display("large_time %0d", large_time);
    $display("large_bits %0d", large_bits);
    $display("link_time %0d", link_time);
    $display("link_bits %0d", link_bits);
    $finish;
  end

endmodule
