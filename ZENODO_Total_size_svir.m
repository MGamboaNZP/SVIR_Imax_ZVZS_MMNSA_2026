function [mvsikp, fprobabilidad, fmasa_marginal_N_S, fmasa_marginal_N_V] = fmasa_Conjunta_N(N, beta, gamma, h, xi, v0, s0, i0)
% FMASA_CONJUNTA_N Computes the joint probability mass functions of final epidemic size (Z^S, Z^V).
%
% Reference: Gamboa, M. (2026). Stochastic analysis of epidemic size and 
% peak infection in an SVIR model with imperfect vaccine and external source of infection.
% Journal: Mathematical Modelling and Numerical Simulation with Applications (MMNSA).
% Publication DOI: https://doi.org/10.53391/2791-8564.1031

    fprobabilidad = zeros(s0+1, v0+1);
    k = 0; p = 0; v = 0;
    mvsikp(:, :, v+1, p+1, k+1) = zeros(s0+1, N);
    mvsikp(1, :, v+1, p+1, k+1) = 1;
    
    for s = 1:s0
        i = 1;
        mvsikp(s+1, i, v+1, p+1, k+1) = gamma / q(beta, xi, gamma, h, N, s, i, v);
        for i = 2:(N-s-v)
            mvsikp(s+1, i, v+1, p+1, k+1) = (i * gamma * mvsikp(s+1, i-1, v+1, p+1, k+1)) / q(beta, xi, gamma, h, N, s, i, v);
        end
    end 
    
    for v = 1:v0
        for s = 0:s0
            i = 1;
            mvsikp(s+1, i, v+1, p+1, k+1) = gamma / q(beta, xi, gamma, h, N, s, i, v);
            for i = 2:(N-s-v)
                mvsikp(s+1, i, v+1, p+1, k+1) = (i * gamma * mvsikp(s+1, i-1, v+1, p+1, k+1)) / q(beta, xi, gamma, h, N, s, i, v);
            end
        end 
    end 
     
    fprobabilidad(k+1, p+1) = mvsikp(s0+1, i0, v0+1, p+1, k+1);
     
    for p = 1:v0 
        for v = 0:(p-1)
            mvsikp(:, :, v+1, p+1, k+1) = zeros(s0+1, N);
        end
        for v = p:v0
            mvsikp(:, :, v+1, p+1, k+1) = zeros(s0+1, N);
            for s = 0:s0
                i = 1;
                mvsikp(s+1, i, v+1, p+1, k+1) = (eta(beta, xi, h, N, v, i) * mvsikp(s+1, i+1, v, p, k+1)) / q(beta, xi, gamma, h, N, s, i, v);
                for i = 2:(N-s-v)
                    mvsikp(s+1, i, v+1, p+1, k+1) = (eta(beta, xi, h, N, v, i) * mvsikp(s+1, i+1, v, p, k+1) + gamma * i * mvsikp(s+1, i-1, v+1, p+1, k+1)) / q(beta, xi, gamma, h, N, s, i, v);
                end
            end 
        end 
        fprobabilidad(k+1, p+1) = mvsikp(s0+1, i0, v0+1, p+1, k+1);
    end

    for k = 1:s0
        p = 0; v = 0;
        mvsikp(:, :, v+1, p+1, k+1) = zeros(s0+1, N);
        for s = k:s0
               i = 1;
               mvsikp(s+1, i, v+1, p+1, k+1) = (lambda(beta, xi, N, s, i) * mvsikp(s, i+1, v+1, p+1, k)) / q(beta, xi, gamma, h, N, s, i, v);
               for i = 2:(N-s-v)
                    mvsikp(s+1, i, v+1, p+1, k+1) = (lambda(beta, xi, N, s, i) * mvsikp(s, i+1, v+1, p+1, k) + i * gamma * mvsikp(s+1, i-1, v+1, p+1, k+1)) / q(beta, xi, gamma, h, N, s, i, v);
               end
        end 
         
        for v = 1:v0
            mvsikp(:, :, v+1, p+1, k+1) = zeros(s0+1, N);
            for s = k:s0
               i = 1;
               mvsikp(s+1, i, v+1, p+1, k+1) = (lambda(beta, xi, N, s, i) * mvsikp(s, i+1, v+1, p+1, k)) / q(beta, xi, gamma, h, N, s, i, v);
               for i = 2:(N-s-v)
                    mvsikp(s+1, i, v+1, p+1, k+1) = (lambda(beta, xi, N, s, i) * mvsikp(s, i+1, v+1, p+1, k) + i * gamma * mvsikp(s+1, i-1, v+1, p+1, k+1)) / q(beta, xi, gamma, h, N, s, i, v);
               end
            end 
        end 
        fprobabilidad(k+1, p+1) = mvsikp(s0+1, i0, v0+1, p+1, k+1);
         
        for p = 1:v0 
            for v = 0:(p-1)
                mvsikp(:, :, v+1, p+1, k+1) = zeros(s0+1, N);
            end
            for v = p:v0
                mvsikp(:, :, v+1, p+1, k+1) = zeros(s0+1, N);
                for s = k:s0
                    i = 1;
                    mvsikp(s+1, i, v+1, p+1, k+1) = (eta(beta, xi, h, N, v, i) * mvsikp(s+1, i+1, v, p, k+1) + lambda(beta, xi, N, s, i) * mvsikp(s, i+1, v+1, p+1, k)) / q(beta, xi, gamma, h, N, s, i, v);
                    for i = 2:(N-s-v)
                        mvsikp(s+1, i, v+1, p+1, k+1) = (eta(beta, xi, h, N, v, i) * mvsikp(s+1, i+1, v, p, k+1) + lambda(beta, xi, N, s, i) * mvsikp(s, i+1, v+1, p+1, k) + gamma * i * mvsikp(s+1, i-1, v+1, p+1, k+1)) / q(beta, xi, gamma, h, N, s, i, v);
                    end
                end 
            end 
            fprobabilidad(k+1, p+1) = mvsikp(s0+1, i0, v0+1, p+1, k+1);
        end
    end
     
    fmasa_marginal_N_V = sum(fprobabilidad);
    fmasa_marginal_N_S = sum(fprobabilidad, 2);
end

% --- Transition Rate Functions ---
function [x] = lambda(beta, xi, N, s, i)
    x = beta * s * i / N + xi * s;
end
function [x] = eta(beta, xi, h, N, v, i)
    x = beta * v * i * h / N + xi * h * v;
end
function [x] = q(beta, xi, gamma, h, N, s, i, v)
    x = beta * s * i / N + xi * s + beta * v * i * h / N + xi * h * v + gamma * i;
end