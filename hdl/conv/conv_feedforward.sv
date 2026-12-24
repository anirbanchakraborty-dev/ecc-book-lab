// conv_feedforward.sv
//
// Rate one-half feedforward convolutional encoder with M flip-flops. The masks G1 and G2 have
// M + 1 bits, newest message bit first, so that octal 5 and 7 are 3'b101 and 3'b111, and octal
// 171 and 133 are 7'b1111001 and 7'b1011011. The pair is combinational in the message bit and
// the state. To end a word, send M zeros after the message.
//
// From "Convolutional Encoders and Trellises" in Error Correction Coding. Synthesizable.

module conv_feedforward #(
    parameter int         M  = 2,
    parameter logic [M:0] G1 = 3'b101,
    parameter logic [M:0] G2 = 3'b111
) (
    input  logic         clk,
    input  logic         clear,        // synchronous, puts the encoder in state 0
    input  logic         valid,        // one message bit is taken at this clock edge
    input  logic         message_bit,
    output logic [1:0]   pair,         // first output bit on the left
    output logic [M-1:0] state         // newest bit on the left
);

    wire [M:0] window = {message_bit, state};

    assign pair = {^(window & G1), ^(window & G2)};

    always_ff @(posedge clk) begin
        if (clear)      state <= '0;
        else if (valid) state <= window[M:1];
    end

endmodule
