% 2D Zak Phase Calculation in MATLAB
clear; clc;

% Parameters
Nx = 100; % Number of kx points
Ny = 100; % Number of ky points
kx = linspace(-pi, pi, Nx); % kx range
ky = linspace(-pi, pi, Ny); % ky range
Zak_phase = zeros(1, Ny); % Initialize Zak phase array

% Loop over ky
for n = 1:Ny
    % Initialize Berry connection
    A_kx = zeros(1, Nx);
    
    % Loop over kx
    for m = 1:Nx
        % Define the Hamiltonian H(kx, ky)
        H = Hamiltonian(kx(m), ky(n)); % Replace with your Hamiltonian
        
        % Solve for eigenvectors and eigenvalues
        [eigenvectors, ~] = eig(H);
        
        % Extract the occupied band eigenvector (e.g., the first band)
        u = eigenvectors(:, 1); % First column is the first band
        
        % Compute Berry connection A_kx = i * <u|d/dkx|u>
        if m < Nx
            % Finite difference for d/dkx
            H_next = Hamiltonian(kx(m+1), ky(n));
            [eigenvectors_next, ~] = eig(H_next);
            u_next = eigenvectors_next(:, 1);
            
            % Berry connection
            A_kx(m) = 1i * dot(u, (u_next - u)./(kx(m+1) - kx(m)));
        else
            % Periodic boundary condition
            H_next = Hamiltonian(kx(1), ky(n));
            [eigenvectors_next, ~] = eig(H_next);
            u_next = eigenvectors_next(:, 1);
            
            % Berry connection
            A_kx(m) = 1i * dot(u, (u_next - u)./kx(1) - kx(m));
        end
    end
    
    % Integrate A_kx over kx to get Zak phase for this ky
    Zak_phase(n) = trapz(kx, A_kx);
end

% Plot Zak phase as a function of ky
figure;
plot(ky, real(Zak_phase), 'LineWidth', 2);
xlabel('k_y');
ylabel('Zak Phase \gamma(k_y)');
title('2D Zak Phase');
grid on;

% Hamiltonian function (replace with your specific Hamiltonian)
function H = Hamiltonian(kx, ky)
    % Example: 2-band model (e.g., a simple topological insulator)
    sigma_x = [0, 1; 1, 0];
    sigma_y = [0, -1i; 1i, 0];
    sigma_z = [1, 0; 0, -1];
    
    % Example Hamiltonian (replace with your model)
    H = sin(kx) * sigma_x + sin(ky) * sigma_y + (2 - cos(kx) - cos(ky)) * sigma_z;
end