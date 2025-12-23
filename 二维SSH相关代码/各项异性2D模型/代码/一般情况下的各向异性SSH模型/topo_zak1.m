clc;
clear;

% Model parameters
wx = 4;  % hopping term wx
wy = 4;  % hopping term wy
vx = 2; % hopping term vx
vy = 2; % hopping term vy

Nk = 100; % Number of k-points
kx_points = linspace(-pi, pi, Nk); % Discretized kx
ky = 0; % Fix ky to 0 for simplicity (1D Zak phase along kx)

% Initialize Zak phase
zak_phase = 0;

% Define the Hamiltonian H(kx, ky)
H_k = @(kx, ky) [
    0, 0, wx + vx * exp(-1i * kx), wy + vy * exp(1i * ky);
    0, 0, wx + vx * exp(1i * kx), wy + vy * exp(-1i * ky);
    wx + vx * exp(1i * kx), wx + vx * exp(-1i * kx), 0, 0;
    wy + vy * exp(-1i * ky), wy + vy * exp(1i * ky), 0, 0
];

% Loop over kx to compute Zak phase
for i = 1:Nk-1
    kx = kx_points(i);
    kx_next = kx_points(i+1);
    
    % Compute eigenvalues and eigenvectors at kx and kx_next
    [eigvec_k, ~] = eig(H_k(kx, ky));         % Eigenvectors at kx
    [eigvec_k_next, ~] = eig(H_k(kx_next, ky)); % Eigenvectors at kx_next
    
    % Select the occupied band (e.g., first band)
    u_k = eigvec_k(:, 1);         % Wavefunction at kx (1st eigenstate)
    u_k_next = eigvec_k_next(:, 1); % Wavefunction at kx_next (1st eigenstate)
    
    % Calculate overlap and phase difference
    phase_diff = angle(u_k' * u_k_next);
    
    % Accumulate Zak phase
    zak_phase = zak_phase + phase_diff;
end

% Normalize Zak phase
zak_phase = mod(zak_phase, 2*pi); % Ensure Zak phase is in [0, 2*pi]

% Output the Zak phase
disp(['Zak Phase: ', num2str(zak_phase)]);
