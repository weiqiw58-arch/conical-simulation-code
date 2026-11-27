function [E, r, theta] = beam_SpiralConePhase(X, Y, params)
%% spiral-conical composite phase modulation
r = sqrt(X.^2 + Y.^2);
theta = mod(angle(X + 1i * Y), 2 * pi);
R0 = params.R0;
w0 = params.w0;
a = params.a;
m1 = params.m1;
coneCoeff = params.coneCoeff;
base = airy((R0 - r) / w0) .* exp(a * (R0 - r) / w0) .* exp(-1i * m1 * theta);
E = base .* exp(-1i * coneCoeff * r);

end