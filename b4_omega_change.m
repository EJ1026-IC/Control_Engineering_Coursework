%% B4) system simulation

clearvars;
close all;
clc;

set(groot, ...
    'defaultFigureColor', 'white', ...
    'defaultAxesColor', 'white', ...
    'defaultAxesXColor', 'black', ...
    'defaultAxesYColor', 'black', ...
    'defaultAxesZColor', 'black', ...
    'defaultTextColor', 'black', ...
    'defaultAxesGridColor', [0.15 0.15 0.15], ...
    'defaultAxesMinorGridColor', [0.5 0.5 0.5], ...
    'defaultLegendColor', 'white', ...
    'defaultLegendTextColor', 'black', ...
    'defaultFigureInvertHardcopy', 'off', ...
    'defaultTextInterpreter', 'latex', ...
    'defaultAxesFontSize', 14, ...                  % Tick-label size
    'defaultAxesLabelFontSizeMultiplier', 1.2);    % x/y-axis label size


% todo: use pole function


%% Define constants

M = 1; % kg - Mass of the pendulum
F = 1; % kg.s^-1 - Friction coefficient
L = 1; % m - Effective pendulum length
g = 9.81; % m.s^-2 - Gravitational acceleration

% constant disturbance d_1 (square)
d1_A = 0.5; % amplitude
d1_T = 25; % half-period

% reference signal d_2 (sinusoidal)
alpha = 1; % magnitude
omega = 10; % frequency

% linearized system

A = [0, 1, 0, 0;
    0, -F/M, 0, 0;
    0, 0, 0, 1;
    0, F/(M*L), g/L, 0];

B = [0; 1/M; 0; -1/(M*L)];

P = [0, 0, 0; 
    1/M, 0, 0;
    0, 0, 0;
    -1/(M*L), 0, 0];

S = [0, 0, 0;
    0,  0, 1;
    0, -omega^2, 0];

C = [1, 0, 0, 0];

Q = [0, -1, 0];


%% Nonlinear System Full information Control Law Design
R = [B, A*B, A^2*B, A^3*B];
p_A = (A+eye(size(A)))^4; % desired polynomial 
K = -[0, 0, 0, 1]*inv(R)*p_A; %#ok<MINV>

Xi = -(omega^2)/(g+omega^2*L);
Pi =    [0, 1, 0;
         0, 0, 1;
         0, Xi, 0;
         0, 0, Xi];

Gamma = [-1, -M*omega^2, F];

% Simulation

T = 20;
tSpan_NL = linspace(0,T,10001)';
tSpan_linear = linspace(0,35,10001)';

x0 = [0, 0, 0, 0, ... % IC at 0 % x(3)=9.22e-1 
    0.5, 0, alpha*omega]'; %d(0)
opts = odeset('RelTol', 1e-10, 'AbsTol', 1e-10);

[t_lin,x_lin] = ode45(@(t,x) odefun(t, x, ...
    A, B, P, S, K, Pi, Gamma, d1_A, d1_T), ...
    tSpan_linear, x0, opts); %x = [s, s_dot, phi, phi_dot, d1, d2, d3]'

[t,x] = ode45(@(t,x) NLodefun(t, x, ...
    M, F, L, g, d1_A, d1_T, S, K, Pi, Gamma), ...
    tSpan_NL, x0, opts); %x = [s, s_dot, phi, phi_dot, d1, d2, d3]'


%reconstructing disturbance and input
x(:,5) = d1_A * (2*(mod(floor(t/d1_T),2) == 0) - 1);
x_lin(:,5) = d1_A * (2*(mod(floor(t/d1_T),2) == 0) - 1);

u = x(:,1:4)*K' + x(:,5:7)*(Gamma - K*Pi)';
u_lin = x_lin(:,1:4)*K' + x_lin(:,5:7)*(Gamma - K*Pi)';



% Plot response
Fontsize = 19;
fontsize = 15;




%% Linear plots

fig1 = figure('Color','w','Position',[100 100 700 700]);
tl = tiledlayout(3,1,'TileSpacing','compact','Padding','compact');

% cart displacement/ x(1)
ax1 = nexttile; 
hold(ax1,'on');
h1 = plot(t_lin, x_lin(:, 6), 'LineWidth', 1.2,'DisplayName', '$d_2$','Color','red'); 
h3 = plot(t_lin, x_lin(:, 1), 'LineWidth', 1.2, 'DisplayName', '$s$', 'Color','green');
grid on; box on;
ax1.TickLabelInterpreter = 'latex';
ax1.GridLineStyle = '--';
ax1.GridAlpha = 0.2;
ax1.XMinorGrid = 'on';
ax1.YMinorGrid = 'on';
ax1.FontSize = fontsize;
title('Cart Displacement and Reference Signal','FontSize', Fontsize);
xlabel('Time (s)','FontSize', Fontsize);
ylabel('$s$ (m)','FontSize', Fontsize);
legend('Location', 'NE', 'Interpreter','latex','FontSize', fontsize);
%hold(ax1,'off');

% angular rotation
ax2 = nexttile; 
hold(ax2,'on');
h2 = plot(t_lin, x_lin(:, 3), 'LineWidth', 1.2, 'DisplayName', 'Linear', 'Color', 'green');
grid on; box on;
ax2.TickLabelInterpreter = 'latex';
ax2.GridLineStyle = '--';
ax2.GridAlpha = 0.2;
ax2.XMinorGrid = 'on';
ax2.YMinorGrid = 'on';
ax2.FontSize = fontsize;
title('Pendulum Angular Rotation','FontSize',Fontsize);
xlabel('Time (s)', 'Interpreter', 'latex','FontSize',Fontsize);
ylabel('$\Phi$ (rad)', 'Interpreter', 'latex','FontSize',Fontsize);
%hold(ax2,'off');
% legend('Location', 'NE', 'Interpreter','latex');

% input and disturbances
ax3 = nexttile; 
hold(ax3,'on');
h1 = plot(t_lin, x_lin(:, 5), 'LineWidth', 1.2, 'DisplayName', '$d_1$','Color','red');
h2 = plot(t_lin, u_lin, 'LineWidth', 1.2, 'DisplayName', '$u$', 'Color','green');
grid on; box on;
ax3.TickLabelInterpreter = 'latex';
ax3.GridLineStyle = '--';
ax3.GridAlpha = 0.2;
ax3.XMinorGrid = 'on';
ax3.YMinorGrid = 'on';
ax3.FontSize = fontsize;
title('Control Input and External Disturbance','FontSize',Fontsize);
xlabel('Time (s)', 'Interpreter', 'latex','FontSize',Fontsize);
ylabel('$u$ (N)', 'Interpreter', 'latex','FontSize',Fontsize);
legend('Location', 'NE', 'Interpreter','latex','FontSize',fontsize); 
%hold(ax3,'off');

% print(fig1,'fig/b4_w10_linear_response','-dpng','-r600');


%% NL plots

fig2 = figure('Color','w','Position',[100 100 700 700]);
tl = tiledlayout(3,1,'TileSpacing','compact','Padding','compact');

% cart displacement/ x(1)
ax1_nl = nexttile; 
hold(ax1_nl,'on');
h1 = plot(t, x(:, 6), 'LineWidth', 1.2,'DisplayName', '$d_2$','Color','red'); %'--o'
h3 = plot(t_lin, x_lin(:, 1), 'LineWidth', 1.2, 'DisplayName', 'Linear', 'Color','green');
h2 = plot(t, x(:, 1), 'LineWidth', 1.2, 'DisplayName', 'Nonlinear', 'Color','blue');
grid on; box on;
ax1_nl.TickLabelInterpreter = 'latex';
ax1_nl.GridLineStyle = '--';
ax1_nl.GridAlpha = 0.2;
ax1_nl.XMinorGrid = 'on';
ax1_nl.YMinorGrid = 'on';
ax1_nl.FontSize = fontsize;
xlim([0,T])
title('Cart Displacement and Reference Signal','FontSize', Fontsize);
xlabel('Time (s)','FontSize', Fontsize);
ylabel('$s$ (m)','FontSize', Fontsize);
legend('Location', 'NW', 'Interpreter','latex','FontSize', fontsize);

% angular rotation
ax2_nl = nexttile; 
hold(ax2_nl,'on');
h2 = plot(t_lin, x_lin(:, 3), 'LineWidth', 1.2, 'DisplayName', 'Linear', 'Color', 'green');
h1 = plot(t, x(:, 3), 'LineWidth', 1.2, 'DisplayName', 'Nonlinear', 'Color', 'blue');
grid on; box on;
ax2_nl.TickLabelInterpreter = 'latex';
ax2_nl.GridLineStyle = '--';
ax2_nl.GridAlpha = 0.2;
ax2_nl.XMinorGrid = 'on';
ax2_nl.YMinorGrid = 'on';
ax2_nl.FontSize = fontsize;
xlim([0,T])
title('Pendulum Angular Rotation','FontSize',Fontsize);
xlabel('Time (s)', 'Interpreter', 'latex','FontSize',Fontsize);
ylabel('$\Phi$ (rad)', 'Interpreter', 'latex','FontSize',Fontsize);
legend('Location', 'SE', 'Interpreter','latex');

% input and disturbances
ax3_nl = nexttile; 
hold(ax3_nl,'on');
h1 = plot(t, x(:, 5), 'LineWidth', 1.2, 'DisplayName', '$d_1$','Color','red');
h2 = plot(t_lin, u_lin, 'LineWidth', 1.2, 'DisplayName', '$u$ linear', 'Color','green');
h3 = plot(t, u, 'LineWidth', 1.2, 'DisplayName', '$u$ nonlinear', 'Color','blue');
grid on; box on;
ax3_nl.TickLabelInterpreter = 'latex';
ax3_nl.GridLineStyle = '--';
ax3_nl.GridAlpha = 0.2;
ax3_nl.XMinorGrid = 'on';
ax3_nl.YMinorGrid = 'on';
ax3_nl.FontSize = fontsize;
xlim([0,T])
title('Control Input and External Disturbance','FontSize',Fontsize);
xlabel('Time (s)', 'Interpreter', 'latex','FontSize',Fontsize);
ylabel('$u$ (N)', 'Interpreter', 'latex','FontSize',Fontsize);
legend('Location', 'NW', 'Interpreter','latex','FontSize',fontsize); 

%}

% print(fig2,'fig/b4_w10_NL_response','-dpng','-r600');




%% Functions

function [dxdt]  = odefun(t, x, ...
    A, B, P, S, K, Pi, Gamma, d1_A, d1_T)

    %odefun: linear system state transition function
    %x = [s, s_dot, phi, phi_dot, d1, d2, d3]'

    dxdt = zeros(7,1); 
    
    if mod(floor(t/d1_T),2) == 0 % d1 square wave 
        x(5) = d1_A;
    else
        x(5) = -d1_A;
    end    
    u_k = K*x(1:4) + (Gamma - K*Pi)*x(5:7);
    
    dxdt(1:4) = A*x(1:4) + B*u_k + P*x(5:7);
    dxdt(5:7) = S*x(5:7);
end


function [dxdt]  = NLodefun(t, x, ...
    M, F, L, g, d1_A, d1_T, S, K, Pi, Gamma)

    %NLodefun: nonlinear system state transition function
    %x = [s, s_dot, phi, phi_dot, d1, d2, d3]'

    dxdt = zeros(7,1); 
    
    if mod(floor(t/d1_T),2) == 0 % d_1 square wave 
        x(5) = d1_A;
    else
        x(5) = -d1_A;
    end
    
    u_k = K*x(1:4) + (Gamma - K*Pi)*x(5:7);
    
    dxdt(1) = x(2);
    dxdt(2) = -F/M*x(2) + u_k/M + x(5)/M;
    dxdt(3) = x(4);
    dxdt(4) = g/L*sin(x(3)) - dxdt(2)/L*cos(x(3));
        
    dxdt(5:7) = S*x(5:7);
end

