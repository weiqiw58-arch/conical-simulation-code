%% ==============================================================
%% Function: ft_sh_phase_screen - Subharmonic Fourier transform atmospheric turbulence phase screen generation
%% Purpose: Combine FFT high-frequency phase screen + subharmonic low-frequency compensation to generate a high-precision turbulence phase screen
%% Output: phz_lo low-frequency phase screen | phz_hi high-frequency phase screen
%% Input:
%%   r0    - Turbulence coherence radius
%%   N     - Phase screen grid size (N×N)
%%   delta - Spatial grid step size
%%   L0    - Turbulence outer scale
%%   l0    - Turbulence inner scale
%% ==============================================================
function [phz_lo,phz_hi] = ft_sh_phase_screen(r0,N,delta,L0,l0)
% UNTITLED Summary of this function goes here
% Detailed explanation goes here

%% 1. Calculate the total size of the simulation area
D = N * delta;

%% 2. Call the Fourier transform function to generate a high-frequency turbulence phase screen
phz_hi = ft_phase_screen(r0,N,delta,L0,l0);

%% 3. Generate spatial Cartesian coordinate grid
[x,y] = meshgrid((-N/2:N/2-1)*delta);

%% 4. Initialize low-frequency phase screen (same size as high-frequency screen)
phz_lo = zeros(size(phz_hi));

%% 5. Subharmonic loop: generate low-frequency compensation phase screen (p=1,2,3)
for p = 1:3
    % Calculate the frequency interval of the current subharmonic
    del_f = 2*pi/(3^p*D);   
    % Generate 3x3 frequency grid coordinate axes
    fx = (-1:1)*del_f;
    % Generate 2D frequency grid
    [fx,fy] = meshgrid(fx,fx);
    
    % Convert to polar coordinates (adapted to the polar symmetry of the turbulence spectrum)
    [th,f] = cart2pol(fx,fy);  
    
    %% 6. Calculation of turbulence characteristic frequencies
    fm = 5.92/l0;               % Frequency corresponding to turbulence inner scale
    f0 = (2*pi)/L0;             % Frequency corresponding to turbulence outer scale
    
    %% 7. Modified von Kármán turbulence phase power spectral density (PSD)
    PSD_phi = r0*exp(-(f/fm).^2)./((f.^2+f0^2).^(11/6));
    % Andrews turbulence power spectrum (original commented code, fully preserved)
    %PSD_phi=r0*f.^(-11/3).*exp(-(f.*l0/3.3).^2).*(1+1.802*f.*l0/3.3-0.254*(f.*l0/3.3).^(7/6));
    
    %% 8. Set zero-frequency component to zero to eliminate DC offset
    PSD_phi(2,2) = 0;
    
    %% 9. Generate random Fourier coefficients
    cn = (randn(3)+1i*randn(3)).*sqrt(PSD_phi)*del_f;
    
    %% 10. Initialize spherical harmonic superposition matrix
    SH = zeros(N);
    
    %% 11. Iterate over 9 frequency points and superimpose spherical harmonics
    for ii = 1:9
        SH = SH + cn(ii)*exp(1i*2*pi*(fx(ii)*x+fy(ii)*y));
    end
    
    %% 12. Accumulate subharmonics and update low-frequency phase screen
    phz_lo = phz_lo + SH;      
    % Take real part and remove mean to ensure the phase screen has no DC component
    phz_lo = real(phz_lo) - mean(real(phz_lo(:)));
end

end