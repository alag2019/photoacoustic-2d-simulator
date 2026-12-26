function r = pa_reconstruct(s,dx,c,t,nz,Nx)
%PA_RECONSTRUCT  Image of nz rows from line-detector data by Fourier inversion.
%   For every lateral frequency kx the signal is a cosine integral over depth
%   frequencies kz with w = c*sqrt(kx^2+kz^2); inverting it is exact for an infinite
%   detector line. A finite line loses the waves that miss it: steep edges fade and
%   amplitudes come out low (limited-view artefacts). t must be evenly spaced from 0.
%   Nx lateral transform length (default: twice the detector, i.e. zero padding)
nx = size(s,2); if nargin < 6, Nx = 2*nx; end
 dt = t(2)-t(1); S = fft(s,Nx,2)*dt; S(1,:) = S(1,:)/2; nk = 2*nz; dk = pi/(nk*dx);
kx = 2*pi/(Nx*dx)*ifftshift(-floor(Nx/2):ceil(Nx/2)-1); kz = ((0:nk-1)+0.5).'*dk; B = cos((0:nz-1).'*dx*kz.')*dk/pi; R = zeros(nz,Nx);
for j = 1:Nx, w = c*hypot(kz,kx(j)); R(:,j) = B*(4*c^2*kz./w.*(cos(w*t(:).')*S(:,j))); end
r = real(ifft(R,[],2)); r = r(:,1:nx); r(1,:) = r(1,:)/2;
end
