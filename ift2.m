function g = ift2(G, delta_f)
% IFT2 2D inverse Fourier transform (with frequency spacing)
%   g = IFT2(G, delta_f) returns the inverse transform, multiplied by (N*delta_f)^2
N = size(G, 1);
g = ifftshift(ifft2(ifftshift(G))) * (N * delta_f)^2;       
% ifft2 operates with the zero point at the corner (i.e., the zero point is at the top-left corner (1,1)); multiplying by (N * delta_f)^2 is to compensate for the physical unit (frequency step) ignored by the machine, so that the light intensity amplitude becomes a real physical value
% iffshift is used twice for convenient viewing
end