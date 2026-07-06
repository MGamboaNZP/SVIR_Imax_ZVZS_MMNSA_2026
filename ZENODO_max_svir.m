function [YYm, esperanza_Y, var_Y] = max_i_svir(N, v0, s0, i0, beta, gamma, xi, h)
% MAX_I_SVIR Computes the  peak infection size distribution (I_max).
% Optimized using a disk-backed 'matfile' structure to prevent memory overflow.
%
% Reference: Gamboa, M. (2026). Stochastic analysis of epidemic size and 
% peak infection in an SVIR model with imperfect vaccine and external source of infection.
% Journal: Mathematical Modelling and Numerical Simulation with Applications (MMNSA).
% Publication DOI: https://doi.org/10.53391/2791-8564.1031

    % Create .mat file with write access to store the large matrix on disk
    mfile = matfile('yvsikm_temp.mat', 'Writable', true);
     
    for m = 2:N
        for v = 0:v0
            for s = 0:s0
                for k = 1:m
                   KM = min(m, N - (v + s));
                   if (k < (KM + 1))
                        for i = 0:k
                            if (k == m)
                               mfile.yvsikm(i+1, k, s+1, v+1, m) = 1;
                            end
                            if ((k < m) && (i == 0))
                               mfile.yvsikm(i+1, k, s+1, v+1, m) = 0;
                            end
                            if ((k < m) && (v + s + i < m) && (i > 0))
                                mfile.yvsikm(i+1, k, s+1, v+1, m) = 0;
                            end
                            if ((k < m) && (v + s + i > (m - 1)) && (i < k) && (i > 0)) % eq 1
                                 if ((v == 0) && (s == 0))
                                     mfile.yvsikm(i+1, k, s+1, v+1, m) = (gamma * i / q(beta, xi, gamma, h, N, s, i, v)) * mfile.yvsikm(i, k, s+1, v+1, m);
                                 end
                                 if ((v ~= 0) && (s == 0))
                                     mfile.yvsikm(i+1, k, s+1, v+1, m) = (eta(beta, xi, h, N, v, i) / q(beta, xi, gamma, h, N, s, i, v)) * mfile.yvsikm(i+2, k, s+1, v, m) + (gamma * i / q(beta, xi, gamma, h, N, s, i, v)) * mfile.yvsikm(i, k, s+1, v+1, m);
                                 end
                                  if ((s ~= 0) && (v == 0))
                                     mfile.yvsikm(i+1, k, s+1, v+1, m) = (lambda(beta, xi, N, s, i) / q(beta, xi, gamma, h, N, s, i, v)) * mfile.yvsikm(i+2, k, s, v+1, m) + (gamma * i / q(beta, xi, gamma, h, N, s, i, v)) * mfile.yvsikm(i, k, s+1, v+1, m);
                                  end
                                  if ((s ~= 0) && (v ~= 0))
                                     mfile.yvsikm(i+1, k, s+1, v+1, m) = (eta(beta, xi, h, N, v, i) / q(beta, xi, gamma, h, N, s, i, v)) * mfile.yvsikm(i+2, k, s+1, v, m) + (lambda(beta, xi, N, s, i) / q(beta, xi, gamma, h, N, s, i, v)) * mfile.yvsikm(i+2, k, s, v+1, m) + (gamma * i / q(beta, xi, gamma, h, N, s, i, v)) * mfile.yvsikm(i, k, s+1, v+1, m);
                                  end
                            end 
                            if ((k < m) && (v + s + i > (m - 1)) && (i == k)) % eq 2
                                 if ((v == 0) && (s == 0))
                                     mfile.yvsikm(i+1, k, s+1, v+1, m) = (gamma * k / q(beta, xi, gamma, h, N, s, i, v)) * mfile.yvsikm(i, k, s+1, v+1, m);
                                 end
                                 if ((v ~= 0) && (s == 0))
                                     mfile.yvsikm(i+1, k, s+1, v+1, m) = (eta(beta, xi, h, N, v, i) / q(beta, xi, gamma, h, N, s, i, v)) * mfile.yvsikm(i+2, k+1, s+1, v, m) + (gamma * i / q(beta, xi, gamma, h, N, s, i, v)) * mfile.yvsikm(i, k, s+1, v+1, m);
                                 end
                                  if ((s ~= 0) && (v == 0))
                                     mfile.yvsikm(i+1, k, s+1, v+1, m) = (lambda(beta, xi, N, s, i) / q(beta, xi, gamma, h, N, s, i, v)) * mfile.yvsikm(i+2, k+1, s, v+1, m) + (gamma * i / q(beta, xi, gamma, h, N, s, i, v)) * mfile.yvsikm(i, k, s+1, v+1, m);
                                  end
                                  if ((s ~= 0) && (v ~= 0))
                                     mfile.yvsikm(i+1, k, s+1, v+1, m) = (eta(beta, xi, h, N, v, i) / q(beta, xi, gamma, h, N, s, i, v)) * mfile.yvsikm(i+2, k+1, s+1, v, m) + (lambda(beta, xi, N, s, i) / q(beta, xi, gamma, h, N, s, i, v)) * mfile.yvsikm(i+2, k+1, s, v+1, m) + (gamma * i / q(beta, xi, gamma, h, N, s, i, v)) * mfile.yvsikm(i, k, s+1, v+1, m);
                                  end
                            end
                        end
                   end
                end
            end
        end
    end

    Y = zeros(1, N, 'single');
    Y(1) = 1;
    for M = 2:N
        Y(M) = mfile.yvsikm(i0+1, 1, s0+1, v0+1, M);
    end
    clear mfile.yvsikm;
    
    YYm = zeros(1, N, 'single');
    for M = 1:(N-1)
        YYm(M) = Y(M) - Y(M+1);
    end
    YYm(N) = Y(N);
     
    esperanza_Y = 0;
    for ii = 1:N
        esperanza_Y = esperanza_Y + ii * YYm(ii);
    end
    
    var_Y = 0;
    for ii = 1:N
        var_Y = var_Y + ii * ii * YYm(ii);
    end
    var_Y = var_Y - esperanza_Y * esperanza_Y;
end

% --- Transition Rate Functions ---
function x = lambda(beta, xi, N, s, i)
    x = (beta * s * i + xi * s) / N;
end
 
function x = eta(beta, xi, h, N, v, i)
    x = (beta * v * i * h + xi * v * h) / N;
end
 
function x = q(beta, xi, gamma, h, N, s, i, v)
    x = (beta * s * i + xi * s + beta * v * i * h + xi * v * h) / N + gamma * i;
end