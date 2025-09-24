% MAIN Solve 1D Poisson equation and compare iterative methods
%
% This script solves the 1D Poisson equation: -lambda * d^2T/dx^2 = f(x) 
% on domain [0,1] with Dirichlet boundary conditions T(0)=0, T(1)=1
% It compares three iterative methods:
% 1. Gradient Descent with fixed step size
% 2. Gradient Descent with optimal step size  
% 3. Conjugate Gradient method

% Clear workspace and close all figures for clean start
clear;              % Clear all variables from workspace
close all;          % Close all open figure windows  
clc;                % Clear command window display

% Read all problem parameters from centralized function
[L, lambda, N, T0, TNm1, eps, h] = read_arguments();

% Generate spatial discretization grid
x = linspace(0, L, N)';         % Full spatial grid: 500 points from 0 to 1
x_interior = x(2:end-1);        % Interior grid points: 498 points (exclude boundaries)
f_vec = zeros(size(x_interior)); % Source term vector: f(x) = 0 everywhere

% Define the three iterative methods to compare
methods = {'fixed', 'optimal', 'cg'};                    % Method identifiers for solver
colors = {'r', 'b', 'g'};                               % Plot colors: red, blue, green
lineStyles = {'--o', '--s', '-'};                       % Line styles for differentiation
method_names = {'Gradient (Fixed Step)', ...            % Display names for legend
                'Gradient (Optimal Step)', ...           % and console output
                'Conjugate Gradient'};

% Create first figure for solution visualization
figure('Name', 'Solution Plot', 'Position', [100, 500, 800, 400]);  % Position: x=100, y=500, width=800, height=400
hold on;            % Allow multiple plots on same axes
grid on;            % Show grid for better readability
xlabel('x');        % X-axis label: spatial coordinate
ylabel('T(x)');     % Y-axis label: temperature/solution
title('Solution T(x) for 1D Poisson Equation');         % Figure title

% Create second figure for convergence analysis
figure('Name', 'Convergence Curves', 'Position', [100, 100, 800, 400]); % Position below solution plot
hold on;                        % Allow multiple convergence curves
grid on;                        % Show grid for better readability
set(gca, 'YScale', 'log');     % Set Y-axis to logarithmic scale for residuals
xlabel('Iteration');            % X-axis label: iteration number
ylabel('Residual ||A*T-b||');  % Y-axis label: L2 norm of residual vector
title('Convergence of Iterative Methods');              % Figure title

% Main computational loop: solve PDE using each iterative method
results = cell(length(methods), 1);    % Pre-allocate cell array to store results from each method
for m = 1:length(methods)               % Loop through all three methods (fixed, optimal, cg)
    method = methods{m};                % Get current method name ('fixed', 'optimal', or 'cg')
    
    % Call the iterative solver for current method
    [T, iter, resnorm, res_hist, converged] = heat_equation_solver_final(N, L, lambda, f_vec, T0, TNm1, method, eps);
    
    % Store all results in structured format for later analysis
    results{m} = struct('method', method, ...      % Method name
                        'T', T, ...                % Solution vector (including boundaries)
                        'iter', iter, ...          % Number of iterations performed
                        'resnorm', resnorm, ...    % Final residual norm
                        'res_hist', res_hist, ...  % Complete residual history
                        'converged', converged);   % Convergence flag (true/false)
    
    % Add solution curve to first figure (solution plot)
    figure(1);                          % Switch to solution plot figure
    plot(x, T, [colors{m} lineStyles{m}], ...    % Plot T(x) vs x with method-specific color/style
         'LineWidth', 1.5, ...                   % Line thickness for visibility
         'DisplayName', method_names{m});         % Legend label for this method
    
    % Add convergence curve to second figure (residual history)
    figure(2);                          % Switch to convergence plot figure
    semilogy(0:iter, res_hist, ...      % Plot residual vs iteration (log scale)
             [colors{m} lineStyles{m}], ... % Method-specific color and line style
             'LineWidth', 1.5, ...      % Line thickness for visibility
             'DisplayName', method_names{m}); % Legend label for this method
    
    % Print convergence status to console for immediate feedback
    if converged                        % Check if method reached tolerance
        fprintf('%s: converged in %d iterations, final residual = %.2e\n', ...
                method_names{m}, iter, resnorm);    % Success message with statistics
    else
        fprintf('%s: did NOT converge, final residual = %.2e\n', ...
                method_names{m}, resnorm);          % Failure message with final residual
    end
end

% Finalize solution plot with exact solution overlay
figure(1);                              % Switch back to solution plot
plot(x, x, 'k:', ...                   % Plot exact solution T(x) = x as black dotted line
     'LineWidth', 2, ...                % Thicker line to emphasize exact solution
     'DisplayName', 'Exact T(x) = x');  % Legend label for exact solution
legend('show', 'Location', 'best');    % Show legend with automatic optimal positioning

% Ensure output directory exists for saving plots
if ~exist(fullfile('..', 'figures'), 'dir')      % Check if figures directory exists
    mkdir(fullfile('..', 'figures'));             % Create directory if it doesn't exist
end

% Save solution plot as PNG file
saveas(gcf, fullfile('..', 'figures', 'solution_plot.png'));  % Save current figure (solution plot)

% Finalize convergence plot and save it
figure(2);                                          % Switch to convergence plot figure
legend('show', 'Location', 'best');               % Add legend with optimal positioning
saveas(gcf, fullfile('..', 'figures', 'convergence_plot.png')); % Save convergence plot as PNG

% Provide user feedback about saved files
fprintf('\nPlots saved to figures/ directory\n'); % Inform user that plots were successfully saved