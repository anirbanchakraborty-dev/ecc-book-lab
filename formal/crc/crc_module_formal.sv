// crc_module_formal.sv
//
// The whole of one generated module, clock by clock, beside a reference that
// divides one message bit at a time and stops where the message stops. Beats
// arrive with gaps or without, messages have any number of beats, and the lanes
// past the end of a message hold anything at all.
//
//   a_valid   crc_valid rises exactly LATENCY clocks after each last beat
//   a_crc     and the CRC shown then is the one the reference computed
//
// The runner sets MODULE to the generated module and the parameters to its own.
// With COVER set, the one goal is two messages finished on neighbouring clocks,
// the first with an empty lane when there are lanes to be empty.
//
// From "Project: Parallel CRC Generator" in Error Correction Coding.

module crc_module_formal #(
    parameter int           R       = 5,
    parameter logic [R-1:0] POLY    = 5'h05,
    parameter logic [R-1:0] INIT    = '0,        // as the register holds it
    parameter logic [R-1:0] XOROUT  = '0,
    parameter int           UNIT    = 4,
    parameter int           LANES   = 1,
    parameter int           EW      = 1,         // bits of the empty input
    parameter int           LATENCY = 1,
    parameter bit           REFIN   = 0,
    parameter bit           REFOUT  = 0
) (
    input logic                  clk,
    input logic                  valid,
    input logic                  last,
    input logic [EW-1:0]         empty,
    input logic [UNIT*LANES-1:0] data
);

    logic rst_n = 1'b0;                          // one clock of reset, then none
    always_ff @(posedge clk) rst_n <= 1'b1;

    logic         crc_valid;
    logic [R-1:0] crc;
    `MODULE dut (.clk(clk), .rst_n(rst_n), .valid(valid), .last(last), .empty(empty),
                 .data(data), .crc_valid(crc_valid), .crc(crc));

    // The reference register after no lane, one lane, and so on up to all of them.
    logic [R-1:0] after [LANES+1];
    logic [R-1:0] held, ended;
    assign after[0] = held;
    for (genvar i = 0; i < LANES; i++) begin : g_lane
        crc_serial #(.R(R), .POLY(POLY), .BITS(UNIT), .UNIT(UNIT), .REFIN(REFIN), .REFOUT(REFOUT))
            lane (.s(after[i]), .d(data[UNIT*i +: UNIT]), .n(after[i+1]));
    end

    always_comb begin
        ended = after[LANES];
        for (int i = 1; i < LANES; i++)
            if (last && int'(empty) == LANES - i) ended = after[i];
    end

    always_ff @(posedge clk) begin
        if (!rst_n)     held <= INIT;
        else if (valid) held <= last ? INIT : ended;
    end

    // The answer waits as many clocks as the module takes.
    logic [LATENCY-1:0] due = '0;
    logic [R-1:0]       answer [LATENCY];
    always_ff @(posedge clk) begin
        due[0]    <= rst_n && valid && last;
        answer[0] <= ended ^ XOROUT;
        for (int i = 1; i < LATENCY; i++) begin
            due[i]    <= rst_n && due[i-1];
            answer[i] <= answer[i-1];
        end
    end

    logic partial = 1'b0;                        // the message now shown had an empty lane
    logic [LATENCY-1:0] part = '0;
    always_ff @(posedge clk) begin
        part[0] <= (LANES == 1) || empty != 0;
        for (int i = 1; i < LATENCY; i++) part[i] <= part[i-1];
        partial <= crc_valid && part[LATENCY-1];
    end

    always_comb begin
        if (rst_n) begin
            a_valid: assert (crc_valid == due[LATENCY-1]);
            if (crc_valid) a_crc: assert (crc == answer[LATENCY-1]);
        end
`ifdef COVER
        c_pair: cover (partial && crc_valid);
`endif
    end

endmodule
