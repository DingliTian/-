% Chern number calculation for a 2D system

% Parameters
t_x = 2;      % hopping parameter in x direction
t_y = 4;      % hopping parameter in y direction
a = 1;        % lattice constant
N = 100;      % Number of k-points in each direction
kx_vals = linspace(-pi, pi, N); % kx values in the Brillouin zone
ky_vals = linspace(-pi, pi, N); % ky values in the Brillouin zone

% Create a grid for the k-points
[kx, ky] = meshgrid(kx_vals, ky_vals);

% Hamiltonian function for a given k (2x2 matrix)
H = @(kx, ky) [0, -t_x - t_y*exp(-1i*kx*a);
               -t_x - t_y*exp(1i*kx*a), 0]; 

% Calculate Berry curvature using finite differences
berry_curvature = zeros(N, N); % initialize Berry curvature grid

for ix = 1:N
    for iy = 1:N
        kx1 = kx_vals(ix); 
        ky1 = ky_vals(iy);
        
        % Perturb k in x and y directions
        kx2 = kx_vals(mod(ix, N) + 1); ky2 = ky_vals(iy);
        kx3 = kx_vals(ix); ky3 = ky_vals(mod(iy, N) + 1);
        
        % Calculate H(k) for different k-points
        H1 = H(kx1, ky1);
        H2 = H(kx2, ky2);
        H3 = H(kx3, ky3);
        
        % Calculate the Berry curvature using finite difference
        % Numerically approximate the Berry curvature using the definition
        U1 = eig(H1);  % Eigenvectors at k1
        U2 = eig(H2);  % Eigenvectors at k2
        U3 = eig(H3);  % Eigenvectors at k3
        
        % Berry curvature approximation (simplified for the 2x2 case)
        %angle()是求相位角，angle（）的取值是-pi到pi，abs()对于实数是求绝对值，对于复数是求其模值，
        % Z为一个复数时，R=abs(Z)，theta=angle(Z),之后利用Z=R。*exp(i*theta)可以将Z复原。

        berry_curvature(ix, iy) = (angle(U1(1)) - angle(U2(1)))*(angle(U1(2)) - angle(U3(2))) / (2*pi);
    end
end

% Integration over the Brillouin zone
integral_berry = sum(berry_curvature(:)) * (kx_vals(2) - kx_vals(1)) * (ky_vals(2) - ky_vals(1));

% Calculate the Chern number
chern_number = integral_berry / (2 * pi);

disp('Chern number:');
disp(chern_number);
