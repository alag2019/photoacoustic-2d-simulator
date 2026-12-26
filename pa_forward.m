function s = pa_forward(p0,dx,c,t,nsens,pad)
%PA_FORWARD  Photoacoustic signals of a 2D initial pressure map.
%   Exact solution of the wave equation in a uniform medium: every spatial frequency
%   k of p0 oscillates as cos(c*k*t). Row 1 of p0 lies next to the detector line.
%   p0 (depth x lateral), dx pixel (m), c speed of sound (m/s), t times (s)
%   nsens detector columns (default all); pad zero padding in pixels (default: far
%   enough that no wrapped wave arrives). s size [nt nsens].
[nz,nx] = size(p0); if nargin < 5 || isempty(nsens), nsens = 1:nx; end
if nargin < 6, pad = ceil(c*max(t)/dx)+8; end
Nz = nz+pad; Nx = nx+pad; P = fft2(p0,Nz,Nx); kz = 2*pi/(Nz*dx)*ifftshift(-floor(Nz/2):ceil(Nz/2)-1).'; kx = 2*pi/(Nx*dx)*ifftshift(-floor(Nx/2):ceil(Nx/2)-1); w = c*hypot(kz,kx);
s = zeros(numel(t),numel(nsens)); for i = 1:numel(t), a = real(ifft(sum(P.*cos(w*t(i)),1)/Nz)); s(i,:) = a(nsens); end       % row 1 = detector line
end
