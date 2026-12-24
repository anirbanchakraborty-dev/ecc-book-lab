// viterbi_bench.sv
//
// Compares the five circuits of hdl/viterbi/ with vectors that run_viterbi.py computes with its Python
// models. The files are read from the working folder, and lengths.svh, written beside them, holds the
// number of lines of each. Each line holds the inputs of one clock and the outputs expected after it.
//
//     branch3.hex, branch4.hex   y1, y2                        | four branch metrics
//     acs2.hex                   metric1, metric0, cost1, cost0 | metric, dropped
//     acs4_small.hex, acs4.hex   metrics, costs                | metric, dropped
//     small2.hex, large2.hex     reset, enable, y1, y2         | ready, dropped, metrics
//     large4.hex                 reset, enable, y1a, y2a, y1b, y2b | ready, dropped, metrics

module viterbi_bench;
`include "lengths.svh"

  logic clk = 1'b0;

  logic [17:0]  branch3_v    [BRANCH3];
  logic [23:0]  branch4_v    [BRANCH4];
  logic [24:0]  acs2_v       [ACS2];
  logic [24:0]  acs4_small_v [ACS4_SMALL];
  logic [47:0]  acs4_v       [ACS4];
  logic [32:0]  small2_v     [SMALL2];
  logic [456:0] large2_v     [LARGE2];
  logic [526:0] large4_v     [LARGE4];

  int wrong_branch, wrong_acs2, wrong_acs4_six, wrong_acs4_tree;
  int wrong_small2, wrong_large2, wrong_large4_six, wrong_large4_tree;

  // branch metrics
  logic signed [2:0] b3_y1, b3_y2;
  logic signed [3:0] b4_y1, b4_y2;
  logic [3:0][2:0]   b3_cost, b3_want;
  logic [3:0][3:0]   b4_cost, b4_want;
  branch_metrics #(.Q(3)) u_branch3 (.y1(b3_y1), .y2(b3_y2), .cost(b3_cost));
  branch_metrics #(.Q(4)) u_branch4 (.y1(b4_y1), .y2(b4_y2), .cost(b4_cost));

  // add, compare and select with two inputs
  logic [5:0] a2_m0, a2_m1, a2_metric, a2_want;
  logic [2:0] a2_c0, a2_c1;
  logic       a2_dropped, a2_want_dropped;
  acs2 #(.W(6), .B(3)) u_acs2 (.metric0(a2_m0), .metric1(a2_m1), .cost0(a2_c0), .cost1(a2_c1),
                               .metric(a2_metric), .dropped(a2_dropped));

  // add, compare and select with four inputs, in both forms and two sizes
  logic [3:0][2:0] s4_metrics;
  logic [3:0][1:0] s4_costs;
  logic [2:0]      s4_six, s4_tree, s4_want;
  logic [1:0]      s4_six_dropped, s4_tree_dropped, s4_want_dropped;
  acs4 #(.W(3), .B(2), .PARALLEL(1)) u_small_six (.metrics(s4_metrics), .costs(s4_costs),
                                                  .metric(s4_six), .dropped(s4_six_dropped));
  acs4 #(.W(3), .B(2), .PARALLEL(0)) u_small_tree (.metrics(s4_metrics), .costs(s4_costs),
                                                   .metric(s4_tree), .dropped(s4_tree_dropped));
  logic [3:0][5:0] a4_metrics;
  logic [3:0][3:0] a4_costs;
  logic [5:0]      a4_six, a4_tree, a4_want;
  logic [1:0]      a4_six_dropped, a4_tree_dropped, a4_want_dropped;
  acs4 #(.W(6), .B(4), .PARALLEL(1)) u_six (.metrics(a4_metrics), .costs(a4_costs),
                                            .metric(a4_six), .dropped(a4_six_dropped));
  acs4 #(.W(6), .B(4), .PARALLEL(0)) u_tree (.metrics(a4_metrics), .costs(a4_costs),
                                             .metric(a4_tree), .dropped(a4_tree_dropped));

  // path metrics of the code with generators 5 and 7
  logic              p_reset, p_enable, p_ready;
  logic signed [2:0] p_y1, p_y2;
  logic [3:0]        p_dropped;
  logic [3:0][4:0]   p_metrics;
  logic [24:0]       p_want;
  path_metrics2 #(.M(2), .G1(5), .G2(7), .Q(3), .W(5)) u_small2 (
      .clk(clk), .reset(p_reset), .enable(p_enable), .y1(p_y1), .y2(p_y2),
      .ready(p_ready), .dropped(p_dropped), .metrics(p_metrics));

  // path metrics of the code with generators 171 and 133
  logic              l_reset, l_enable, l_ready;
  logic signed [2:0] l_y1, l_y2;
  logic [63:0]       l_dropped;
  logic [63:0][5:0]  l_metrics;
  logic [448:0]      l_want;
  path_metrics2 #(.W(6)) u_large2 (
      .clk(clk), .reset(l_reset), .enable(l_enable), .y1(l_y1), .y2(l_y2),
      .ready(l_ready), .dropped(l_dropped), .metrics(l_metrics));

  // the same code with two ticks for each clock
  logic              f_reset, f_enable, f_ready, g_ready;
  logic signed [2:0] f_y1a, f_y2a, f_y1b, f_y2b;
  logic [63:0][1:0]  f_dropped, g_dropped;
  logic [63:0][5:0]  f_metrics, g_metrics;
  logic [512:0]      f_want;
  path_metrics4 #(.W(6), .PARALLEL(1)) u_large_six (
      .clk(clk), .reset(f_reset), .enable(f_enable), .y1a(f_y1a), .y2a(f_y2a), .y1b(f_y1b), .y2b(f_y2b),
      .ready(f_ready), .dropped(f_dropped), .metrics(f_metrics));
  path_metrics4 #(.W(6), .PARALLEL(0)) u_large_tree (
      .clk(clk), .reset(f_reset), .enable(f_enable), .y1a(f_y1a), .y2a(f_y2a), .y1b(f_y1b), .y2b(f_y2b),
      .ready(g_ready), .dropped(g_dropped), .metrics(g_metrics));

  task automatic tick();
    #1 clk = 1'b1;
    #1 clk = 1'b0;
  endtask

  initial begin
    $readmemh("branch3.hex", branch3_v);
    $readmemh("branch4.hex", branch4_v);
    $readmemh("acs2.hex", acs2_v);
    $readmemh("acs4_small.hex", acs4_small_v);
    $readmemh("acs4.hex", acs4_v);
    $readmemh("small2.hex", small2_v);
    $readmemh("large2.hex", large2_v);
    $readmemh("large4.hex", large4_v);

    foreach (branch3_v[i]) begin
      {b3_y1, b3_y2, b3_want} = branch3_v[i];
      #1;
      if (b3_cost !== b3_want) wrong_branch++;
    end
    foreach (branch4_v[i]) begin
      {b4_y1, b4_y2, b4_want} = branch4_v[i];
      #1;
      if (b4_cost !== b4_want) wrong_branch++;
    end
    foreach (acs2_v[i]) begin
      {a2_m1, a2_m0, a2_c1, a2_c0, a2_want, a2_want_dropped} = acs2_v[i];
      #1;
      if ({a2_metric, a2_dropped} !== {a2_want, a2_want_dropped}) wrong_acs2++;
    end
    foreach (acs4_small_v[i]) begin
      {s4_metrics, s4_costs, s4_want, s4_want_dropped} = acs4_small_v[i];
      #1;
      if ({s4_six, s4_six_dropped} !== {s4_want, s4_want_dropped}) wrong_acs4_six++;
      if ({s4_tree, s4_tree_dropped} !== {s4_want, s4_want_dropped}) wrong_acs4_tree++;
    end
    foreach (acs4_v[i]) begin
      {a4_metrics, a4_costs, a4_want, a4_want_dropped} = acs4_v[i];
      #1;
      if ({a4_six, a4_six_dropped} !== {a4_want, a4_want_dropped}) wrong_acs4_six++;
      if ({a4_tree, a4_tree_dropped} !== {a4_want, a4_want_dropped}) wrong_acs4_tree++;
    end
    foreach (small2_v[i]) begin
      {p_reset, p_enable, p_y1, p_y2, p_want} = small2_v[i];
      tick();
      if ({p_ready, p_dropped, p_metrics} !== p_want) wrong_small2++;
    end
    foreach (large2_v[i]) begin
      {l_reset, l_enable, l_y1, l_y2, l_want} = large2_v[i];
      tick();
      if ({l_ready, l_dropped, l_metrics} !== l_want) wrong_large2++;
    end
    foreach (large4_v[i]) begin
      {f_reset, f_enable, f_y1a, f_y2a, f_y1b, f_y2b, f_want} = large4_v[i];
      tick();
      if ({f_ready, f_dropped, f_metrics} !== f_want) wrong_large4_six++;
      if ({g_ready, g_dropped, g_metrics} !== f_want) wrong_large4_tree++;
    end

    $display("wrong_branch %0d wrong_acs2 %0d wrong_acs4_six %0d wrong_acs4_tree %0d",
             wrong_branch, wrong_acs2, wrong_acs4_six, wrong_acs4_tree);
    $display("wrong_small2 %0d wrong_large2 %0d wrong_large4_six %0d wrong_large4_tree %0d",
             wrong_small2, wrong_large2, wrong_large4_six, wrong_large4_tree);
    $finish;
  end

endmodule
