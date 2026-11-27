function phz = ft_phase_screen(r0, N, delta, L0, l0)
% FT_PHASE_SCREEN Generates a high-frequency phase screen (FFT method), what is generated is high frequency!!!!!!
%   r0  - Turbulence strength parameter (0.033*Cn2*2*pi*k^2*delta)
%   N   - Number of grid points
%   delta - Spatial step size (m)
%   L0, l0 - Outer scale and inner scale (m)
del_f = 2*pi/(N*delta);                                                 % Calculate frequency-domain step size
fx = (-N/2:N/2-1)*del_f;                                                % Generate frequency-domain direction coordinate axis
[fx, fy] = meshgrid(fx, fx);                                            % Construct 2D grid, 512 * 512
[~, f] = cart2pol(fx, fy);                                              
% cart2pol is the "Cartesian to polar" function. It converts (horizontal slope, vertical slope) at each pixel into (direction angle of slope, total slope magnitude)
% ~ means ignoring this return value; originally it should return θ and magnitude f
fm = 5.92/l0;                                                           % Spatial cutoff frequency corresponding to inner scale; determines the finest degree of beam fragmentation (high-frequency boundary)
f0 = (2*pi)/L0;                                                         % Spatial cutoff frequency corresponding to outer scale; determines the slowest speed of beam wander (low-frequency boundary)
PSD_phi = r0 * exp(-(f/fm).^2) ./ ((f.^2 + f0^2).^(11/6));              
% Von Kármán turbulence phase power spectral density (Phase Power Spectral Density)
% When energy breaks from large vortices (big waves) into small vortices (ripples), the energy decay law is fixed (-11/3 power)
% Like making frosted glass, this formula can tell you, when creating undulations, how much height the coarse texture should have, how much the medium texture should have, and how much the fine texture should have
PSD_phi(N/2+1, N/2+1) = 0;                                              % Remove DC component, because overall synchronous change is meaningless; we should focus on phase differences, absolute phase magnitude cannot be measured
cn = (randn(N) + 1i*randn(N)) .* sqrt(PSD_phi) * del_f;                 
% Add "pigment" to the "frosted glass" and cast frosted glass according to the "von Kármán turbulence phase power spectral density formula"; due to the definition of MATLAB's discrete Fourier transform, it must also be multiplied by a frequency-domain step size
phz = real(ift2(cn, 1));                                                % Convert the phase spectrum from frequency domain back to spatial domain, and to comply with the physical definition of phase, remove the imaginary part and keep the real part
end