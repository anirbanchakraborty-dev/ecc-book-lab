// conv_recursive.sv
//
// Rate one-half recursive systematic convolutional encoder with M flip-flops, in the direct form.
// The first output is the message bit itself and the second is the message times G2/G1, where the
// masks have M + 1 bits, newest bit first, and the first bit of G1 must be 1. While tail is high
// the encoder takes the feedback bit as its input, so a 0 enters the register at each tick and M
// ticks bring it to state 0.
//
// From "Convolutional Encoders and Trellises" in Error Correction Coding. Synthesizable.

module conv_recursive #(
    parameter int         M  = 2,
    parameter logic [M:0] G1 = 3'b101, // feedback
    parameter logic [M:0] G2 = 3'b111  // second output
) (
    input  logic         clk,
    input  logic         clear,        // synchronous, puts the encoder in state 0
    input  logic         valid,        // one bit is taken at this clock edge
    input  logic         tail,         // end the word, message_bit is ignored
    input  logic         message_bit,
    output logic [1:0]   pair,         // systematic bit on the left
    output logic [M-1:0] state         // newest bit on the left
);

    wire       feedback = ^(state & G1[M-1:0]);
    wire       first    = tail ? feedback : message_bit;
    wire [M:0] window   = {first ^ feedback, state};

    assign pair = {first, ^(window & G2)};

    always_ff @(posedge clk) begin
        if (clear)      state <= '0;
        else if (valid) state <= window[M:1];
    end

    if (!G1[M]) begin : g_check
        $error("the first bit of G1 must be 1");
    end

endmodule
