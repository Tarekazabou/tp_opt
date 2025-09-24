function [L, lambda, N, T0, TNm1, eps, h] = read_arguments()
% READ_ARGUMENTS Return problem parameters for 1D Poisson equation solver
%
% This function centralizes all problem parameters for the 1D Poisson equation:
% -lambda * d^2T/dx^2 = f(x) on domain [0,L] with Dirichlet boundary conditions
%
% Outputs:
%   L      : domain length (spatial extent of the problem)
%   lambda : coefficient in PDE (-lambda * d^2T/dx^2 = f(x))
%   N      : total number of nodes (including boundaries)
%   T0     : left Dirichlet boundary condition T(0)
%   TNm1   : right Dirichlet boundary condition T(L)
%   eps    : convergence tolerance for iterative methods
%   h      : grid spacing (distance between consecutive nodes)

    % Physical domain parameters
    L = 1;              % Domain length: x ∈ [0, 1] (unit interval)
    lambda = 1;         % PDE coefficient: controls diffusion strength
    
    % Numerical discretization parameters
    N = 500;            % Total grid points (498 interior + 2 boundary points)
    
    % Boundary conditions (Dirichlet type)
    T0 = 0;             % Left boundary condition: T(x=0) = 0
    TNm1 = 1;           % Right boundary condition: T(x=1) = 1
    
    % Iterative solver parameters
    eps = 1e-6;         % Convergence tolerance: ||residual|| < eps
    
    % Derived parameters
    h = L / (N-1);      % Grid spacing: h = 1/499 ≈ 0.002 (uniform mesh)
end