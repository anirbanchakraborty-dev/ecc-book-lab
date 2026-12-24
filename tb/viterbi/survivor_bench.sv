// survivor_bench.sv
//
// The bench of the survivor circuits of "Survivor Memory and High-Speed Viterbi" in Error Correction
// Coding. run_survivor.py writes the vectors from its Python models, compiles this file with Verilator
// and reads the result lines. Each vector holds the inputs of one clock and the outputs that must
// stand after it. message is compared only where ready must be 1.

module survivor_bench;

  `include "lengths.svh"

  logic clk = 1'b0;

  task automatic tick();
    #1 clk = 1'b1;
    #1 clk = 1'b0;
  endtask

  // both units with M = 2 and DEPTH = 5
  logic       s_reset, s_enable;
  logic [3:0] s_dropped;
  logic [1:0] s_start;
  logic       sx_ready, sx_message, st_ready, st_message;
  logic       sx_ready_want, sx_message_want, st_ready_want, st_message_want;
  survivor_exchange #(.M(2), .DEPTH(5)) u_small_x (
      .clk, .reset(s_reset), .enable(s_enable), .dropped(s_dropped), .start(s_start),
      .ready(sx_ready), .message(sx_message));
  survivor_traceback #(.M(2), .DEPTH(5)) u_small_t (
      .clk, .reset(s_reset), .enable(s_enable), .dropped(s_dropped), .start(s_start),
      .ready(st_ready), .message(st_message));

  // both units with M = 6 and DEPTH = 64
  logic        l_reset, l_enable;
  logic [63:0] l_dropped;
  logic [5:0]  l_start;
  logic        lx_ready, lx_message, lt_ready, lt_message;
  logic        lx_ready_want, lx_message_want, lt_ready_want, lt_message_want;
  survivor_exchange u_large_x (
      .clk, .reset(l_reset), .enable(l_enable), .dropped(l_dropped), .start(l_start),
      .ready(lx_ready), .message(lx_message));
  survivor_traceback u_large_t (
      .clk, .reset(l_reset), .enable(l_enable), .dropped(l_dropped), .start(l_start),
      .ready(lt_ready), .message(lt_message));

  // path_metrics2 for 171/133 in front of both units, whose starting state is always 0
  logic              c_reset, c_enable, c_tick;
  logic signed [2:0] c_y1, c_y2;
  logic [63:0]       c_dropped;
  logic [63:0][5:0]  c_metrics;
  logic              cx_ready, cx_message, ct_ready, ct_message;
  logic              cx_ready_want, cx_message_want, ct_ready_want, ct_message_want;
  path_metrics2 u_array (
      .clk, .reset(c_reset), .enable(c_enable), .y1(c_y1), .y2(c_y2), .ready(c_tick),
      .dropped(c_dropped), .metrics(c_metrics));
  survivor_exchange u_chain_x (
      .clk, .reset(c_reset), .enable(c_tick), .dropped(c_dropped), .start(6'd0),
      .ready(cx_ready), .message(cx_message));
  survivor_traceback u_chain_t (
      .clk, .reset(c_reset), .enable(c_tick), .dropped(c_dropped), .start(6'd0),
      .ready(ct_ready), .message(ct_message));

  logic [11:0] small_rows[SMALL];
  logic [75:0] large_rows[LARGE];
  logic [11:0] chain_rows[CHAIN];
  int wrong_small_x = 0, wrong_small_t = 0, wrong_large_x = 0;
  int wrong_large_t = 0, wrong_chain_x = 0, wrong_chain_t = 0;

  function automatic int differ(input logic ready, input logic message, input logic ready_want,
                                input logic message_want);
    return int'(ready !== ready_want || (ready_want && message !== message_want));
  endfunction

  initial begin
    $readmemh("small.hex", small_rows);
    $readmemh("large.hex", large_rows);
    $readmemh("chain.hex", chain_rows);
    foreach (small_rows[i]) begin
      {s_reset, s_enable, s_dropped, s_start, sx_ready_want, sx_message_want, st_ready_want, st_message_want} =
          small_rows[i];
      tick();
      wrong_small_x += differ(sx_ready, sx_message, sx_ready_want, sx_message_want);
      wrong_small_t += differ(st_ready, st_message, st_ready_want, st_message_want);
    end
    foreach (large_rows[i]) begin
      {l_reset, l_enable, l_dropped, l_start, lx_ready_want, lx_message_want, lt_ready_want, lt_message_want} =
          large_rows[i];
      tick();
      wrong_large_x += differ(lx_ready, lx_message, lx_ready_want, lx_message_want);
      wrong_large_t += differ(lt_ready, lt_message, lt_ready_want, lt_message_want);
    end
    foreach (chain_rows[i]) begin
      {c_reset, c_enable, c_y1, c_y2, cx_ready_want, cx_message_want, ct_ready_want, ct_message_want} =
          chain_rows[i];
      tick();
      wrong_chain_x += differ(cx_ready, cx_message, cx_ready_want, cx_message_want);
      wrong_chain_t += differ(ct_ready, ct_message, ct_ready_want, ct_message_want);
    end
    $display("wrong_small_x %0d", wrong_small_x);
    $display("wrong_small_t %0d", wrong_small_t);
    $display("wrong_large_x %0d", wrong_large_x);
    $display("wrong_large_t %0d", wrong_large_t);
    $display("wrong_chain_x %0d", wrong_chain_x);
    $display("wrong_chain_t %0d", wrong_chain_t);
    $finish;
  end

endmodule
