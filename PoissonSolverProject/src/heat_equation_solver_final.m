function [T, iter, resnorm, res_hist, converged] = heat_equation_solver_final(N, L, lambda, f_vec, T0, TNm1, method, tol)
% HEAT_EQUATION_SOLVER_FINAL Solve 1D Poisson equation using iterative methods
%
% This function solves the discretized 1D Poisson equation:
% -lambda * d^2T/dx^2 = f(x) with Dirichlet boundary conditions T(0)=T0, T(L)=TNm1
% 
% The PDE is discretized using finite differences, resulting in the linear system:
% A * T_interior = b, where A is tridiagonal and T_interior contains interior node values
%
% Inputs:
%   N      - Total number of grid points (including boundaries)
%   L      - Domain length  
%   lambda - Diffusion coefficient in PDE
%   f_vec  - Source term values at interior points [vector of length N-2]
%   T0     - Left boundary condition T(0)  
%   TNm1   - Right boundary condition T(L)
%   method - Iterative method: 'fixed', 'optimal', or 'cg'
%   tol    - Convergence tolerance
%
% Outputs:
%   T        - Complete solution vector [length N] including boundaries
%   iter     - Number of iterations performed
%   resnorm  - Final residual norm ||A*T-b||
%   res_hist - Complete residual history [vector of length iter+1]
%   converged- Boolean flag indicating successful convergence

    % Calculate spatial grid spacing
    h = L/(N-1);                        % Uniform grid spacing: h = L/(N-1)
    
    % Build coefficient matrix A for discretized second derivative operator
    % The finite difference approximation: -lambda*d^2T/dx^2 ≈ -lambda*(T_{i-1} - 2*T_i + T_{i+1})/h^2
    % This gives the tridiagonal system: A*T_interior = b
    main_diag = (2*lambda/h^2) * ones(N-2,1);  % Main diagonal: 2λ/h² coefficients
    off_diag = (-lambda/h^2) * ones(N-3,1);    % Off-diagonals: -λ/h² coefficients  
    A = diag(main_diag) + diag(off_diag,1) + diag(off_diag,-1); % Assemble tridiagonal matrix
    
    % Build right-hand side vector incorporating boundary conditions
    b = f_vec(:);                       % Start with source term f(x) at interior points
    % Modify first equation to include left boundary contribution
    b(1) = b(1) + (lambda*T0)/h^2;      % Add λ*T0/h² from left boundary T(0)=T0
    % Modify last equation to include right boundary contribution  
    b(end) = b(end) + (lambda*TNm1)/h^2; % Add λ*T(L)/h² from right boundary T(L)=TNm1
    
    % Initialize solution vector for interior points only
    T_interior = zeros(N-2,1);          % Initial guess: T = 0 at all interior points
    
    % Initialize iteration tracking variables
    maxIter = 20000;                    % Maximum allowed iterations (increased for slow methods)
    iter = 0;                           % Current iteration counter
    res_hist = zeros(maxIter+1,1);      % Pre-allocate residual history array
    res_hist(1) = norm(A*T_interior - b); % Initial residual: ||A*T^(0) - b||
    converged = false;                  % Convergence flag (initially false)
    
    % Select and execute the specified iterative method
    switch lower(method)                % Convert method name to lowercase for case-insensitive matching
        case 'fixed'
            % GRADIENT DESCENT WITH FIXED STEP SIZE
            % Uses constant step size α = 1.8/λ_max for stability and reasonable convergence
            
            % Estimate largest eigenvalue of matrix A for step size selection
            lambda_max = 4*lambda/h^2;      % Theoretical largest eigenvalue ≈ 4λ/h² for tridiagonal Laplacian
            alpha = 1.8/lambda_max;        % Fixed step size: slightly less than 2/λ_max for guaranteed convergence
            
            % Fixed-step gradient descent iteration: T^(k+1) = T^(k) - α*(A*T^(k) - b)
            for k = 1:maxIter               % Main iteration loop
                residual = A*T_interior - b;    % Compute current residual vector r^(k) = A*T^(k) - b
                T_interior = T_interior - alpha*residual; % Update solution: T^(k+1) = T^(k) - α*r^(k)
                iter = k;                   % Update iteration counter
                res_hist(k+1) = norm(A*T_interior - b); % Compute and store residual norm for convergence plot
                
                % Check convergence criterion
                if res_hist(k+1) < tol      % If ||r^(k+1)|| < tolerance
                    converged = true;       % Set convergence flag
                    break;                  % Exit iteration loop
                end
            end
            
        case 'optimal'
            % GRADIENT DESCENT WITH OPTIMAL STEP SIZE  
            % Computes optimal step size α_k = (r^T*r)/(r^T*A*r) at each iteration
            % This minimizes the error in the direction of the current gradient
            
            for k = 1:maxIter               % Main iteration loop
                residual = A*T_interior - b;    % Compute current residual vector r^(k) = A*T^(k) - b
                
                % Early convergence check before computing step size
                if norm(residual) < tol     % If ||r^(k)|| < tolerance  
                    converged = true;       % Set convergence flag
                    iter = k-1;             % Adjust iteration count (converged before this iteration)
                    break;                  % Exit iteration loop
                end
                
                % Compute optimal step size that minimizes ||T^(k+1) - T*||²
                A_residual = A*residual;    % Compute A*r^(k) (needed for denominator)
                alpha = (residual'*residual)/(residual'*A_residual); % Optimal step: α_k = r^T*r / r^T*A*r
                
                % Update solution using optimal step size
                T_interior = T_interior - alpha*residual; % T^(k+1) = T^(k) - α_k*r^(k)
                iter = k;                   % Update iteration counter  
                res_hist(k+1) = norm(A*T_interior - b); % Store residual norm for plotting
                
                % Check convergence after update
                if res_hist(k+1) < tol      % If ||r^(k+1)|| < tolerance
                    converged = true;       % Set convergence flag
                    break;                  % Exit iteration loop
                end
            end
            
        case 'cg'
            % CONJUGATE GRADIENT METHOD
            % Uses conjugate directions to achieve optimal convergence for symmetric positive definite systems
            % Theoretically converges in at most n iterations for n×n system
            
            % Initialize conjugate gradient variables
            r = b - A*T_interior;       % Initial residual: r^(0) = b - A*T^(0)
            p = r;                      % Initial search direction: p^(0) = r^(0) (steepest descent direction)
            rsold = r'*r;              % Initial residual squared norm: ||r^(0)||²
            
            for k = 1:maxIter           % Main CG iteration loop
                % Early convergence check using residual norm
                if sqrt(rsold) < tol    % If ||r^(k)|| < tolerance
                    converged = true;   % Set convergence flag  
                    iter = k-1;         % Adjust iteration count (converged before this iteration)
                    break;              % Exit iteration loop
                end
                
                % Compute step size along conjugate direction p^(k)
                Ap = A*p;               % Matrix-vector product: A*p^(k)
                alpha = rsold/(p'*Ap);  % Step size: α_k = ||r^(k)||² / (p^(k))^T * A * p^(k)
                
                % Update solution along conjugate direction
                T_interior = T_interior + alpha*p;  % T^(k+1) = T^(k) + α_k * p^(k)
                
                % Update residual (more efficient than recomputing A*T-b)
                r = r - alpha*Ap;       % r^(k+1) = r^(k) - α_k * A * p^(k)
                iter = k;               % Update iteration counter
                res_hist(k+1) = norm(A*T_interior - b); % Store true residual norm for plotting
                
                % Check convergence after update
                if res_hist(k+1) < tol  % If ||r^(k+1)|| < tolerance
                    converged = true;   % Set convergence flag
                    break;              % Exit iteration loop
                end
                
                % Compute conjugacy parameter for next search direction
                rsnew = r'*r;           % New residual squared norm: ||r^(k+1)||²
                beta = rsnew/rsold;     % Conjugacy parameter: β_k = ||r^(k+1)||² / ||r^(k)||²
                
                % Update search direction to maintain conjugacy
                p = r + beta*p;         % New search direction: p^(k+1) = r^(k+1) + β_k * p^(k)
                rsold = rsnew;          % Update residual norm for next iteration
            end
            
        otherwise
            % Handle invalid method specification
            error('Method must be ''fixed'', ''optimal'', or ''cg'''); % Throw error for unsupported method
    end
    
    % Post-processing: prepare output data
    res_hist = res_hist(1:iter+1);     % Trim pre-allocated residual history to actual length
    
    % Assemble complete solution vector including boundary values
    T = [T0; T_interior; TNm1];        % Concatenate: [left_boundary; interior_solution; right_boundary]
    resnorm = res_hist(end);           % Final residual norm (last entry in residual history)
end