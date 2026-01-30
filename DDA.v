//in the top-level module ///////////////////
module lorenz_euler_top (
    input  wire        CLOCK_50,
    input  wire        RESET_N,      
    output wire signed [26:0] x_out,
    output wire signed [26:0] y_out,
    output wire signed [26:0] z_out,
    output wire                AnalogClock
);
// clock divider to slow system down for testing
    reg [4:0] count;
// analog update divided clock
    always @(posedge CLOCK_50) begin
        if (!RESET_N) count <= 5'd0;
        else          count <= count + 5'd1;
    end
    assign AnalogClock = (count == 0);

//parameters and Initial values
    localparam signed [26:0] SIGMA = 27'sd10485760; // 10.0
    localparam signed [26:0] RHO   = 27'sd29360128; // 28.0
    localparam signed [26:0] BETA  = 27'sd2796203;  // 8/3

    localparam signed [26:0] X0 = -27'sd1048576;    // -1.0
    localparam signed [26:0] Y0 = 27'sd104858;      // 0.1
    localparam signed [26:0] Z0 = 27'sd26214400;    // 25.0
//current state values
    wire signed [26:0] xk, yk, zk;
    assign x_out = xk;
    assign y_out = yk;
    assign z_out = zk;

    wire signed [31:0] dx_raw, dy_raw, dz_raw;//Increasing the bit width to avoid overflow 
    wire signed [26:0] y_minus_x = yk - xk;//y-x
    wire signed [26:0] rho_minus_z = RHO - zk;//RHO - zk

    signed_mult_wide mul_dx (.out(dx_raw), .a(SIGMA), .b(y_minus_x));//dx = sigma * (y - x)
// dy = x * (rho - z) - y    
    wire signed [31:0] x_times_rhomz;
    signed_mult_wide mul_dy1(.out(x_times_rhomz), .a(xk), .b(rho_minus_z));
    assign dy_raw = x_times_rhomz - { {5{yk[26]}}, yk }; 
 // dz = x*y - beta*z
    wire signed [31:0] x_times_y, beta_times_z;
    signed_mult_wide mul_dz1(.out(x_times_y), .a(xk), .b(yk));
    signed_mult_wide mul_dz2(.out(beta_times_z), .a(BETA), .b(zk));
    assign dz_raw = x_times_y - beta_times_z;
//Lorenz integrator
    integrator_7_20 ix(.out(xk), .deriv(dx_raw), .InitialOut(X0), .clk(AnalogClock), .reset(RESET_N));
    integrator_7_20 iy(.out(yk), .deriv(dy_raw), .InitialOut(Y0), .clk(AnalogClock), .reset(RESET_N));
    integrator_7_20 iz(.out(zk), .deriv(dz_raw), .InitialOut(Z0), .clk(AnalogClock), .reset(RESET_N));

endmodule

//////////////////////////////////////////////////
//// signed mult of 7.20 format 2'comp////////////
//////////////////////////////////////////////////
module signed_mult_wide (
    output signed [31:0] out,
    input  signed [26:0] a,
    input  signed [26:0] b
);
// intermediate full bit length
    wire signed [53:0] mult_out = a * b;
// select bits for 7.20 fixed point
    assign out = mult_out[51:20]; 
endmodule

/////////////////////////////////////////////////
//// integrator /////////////////////////////////
/////////////////////////////////////////////////
module integrator_7_20(
    output signed [26:0] out,        //the state variable V
    input  signed [31:0] deriv,      //the dV/dt function
    input  signed [26:0] InitialOut, //the initial state variable V
    input  clk, reset
);
    reg signed [34:0] v1;

    always @(posedge clk) begin
        if (reset == 0) begin
            v1 <= {InitialOut, 8'b0}; 
        end else begin

            v1 <= v1 + $signed(deriv); 
        end
    end

    assign out = v1[34:8];
endmodule

//////////////////////////////////////////////////
module testbench();

    reg         clk_50;
    reg         reset_n;       
    
    wire signed [26:0] x_out;
    wire signed [26:0] y_out;
    wire signed [26:0] z_out;
    wire               analog_clk;

    initial clk_50 = 1'b0;
    always #10 clk_50 = ~clk_50;

    initial begin

        reset_n = 1'b0;        
        #100;
        reset_n = 1'b1;
        #10000000; 
        $display("Simulation finished.");
        $stop;
    end

// connecting the integrators and testbench.
    lorenz_euler_top DUT (
        .CLOCK_50    (clk_50),
        .RESET_N     (reset_n),
        .x_out       (x_out),
        .y_out       (y_out),
        .z_out       (z_out),
        .AnalogClock (analog_clk)
    );
//Make Modelsim solution vectors to Python
integer fd;
integer k;

initial begin
  fd = $fopen("lorenz_vectors.csv","w");
  $fwrite(fd, "k,time_ns,x,y,z\n");
  k = 0;
end

// update value when posedage analog_clk
always @(posedge analog_clk) begin
  if (reset_n) begin
    $fwrite(fd, "%0d,%0t,%0d,%0d,%0d\n",
            k, $time, x_out, y_out, z_out);
    k = k + 1;
  end
end

final begin
  $fclose(fd);
end


endmodule