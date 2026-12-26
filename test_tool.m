c = 1500; dx = 20e-6; nz = 160; f = @(z) exp(-((z-1.2e-3)/0.12e-3).^2); z = (0:nz-1).'*dx; t = (0:20:1400)*1e-9;
s = pa_forward(repmat(f(z),1,16),dx,c,t,5,0); % no lateral padding: a plane wave; d'Alembert solution, periodic images are out of range
L = nz*dx; e = 0.5*(f(c*t)+f(-c*t+0)+f(L-c*t)); assert(max(abs(s-e(:))) < 1e-6,'plane wave %g',max(abs(s-e(:))));
% small Gaussian source: arrival time and 1/sqrt(distance) decay, linearity
[X,Z] = meshgrid((0:199)*dx,(0:149)*dx); g = @(x0,z0) exp(-((X-x0).^2+(Z-z0).^2)/(0.08e-3)^2); t = (0:5:3000)*1e-9; a = pa_forward(g(2e-3,0.8e-3),dx,c,t,101); b = pa_forward(g(2e-3,1.6e-3),dx,c,t,101);
[ma,i] = max(a); [mb,j] = max(b); assert(abs((t(j)-t(i))*c-0.8e-3) < 1e-5,'delay'); assert(abs(ma/mb-sqrt(2)) < 0.03,'cylindrical spreading %g',ma/mb);
% reconstruction puts the source where it was, with the right strength
s = pa_forward(g(2e-3,1e-3),dx,c,t); r = pa_reconstruct(s,dx,c,t,150); [m,k] = max(r(:)); assert(hypot(X(k)-2e-3,Z(k)-1e-3) < 1.6*dx,'position'); assert(m > 0.7 && m < 1.02,'amplitude %g',m);
p0 = repmat(f(z),1,64); t = (0:5:1100)*1e-9; r = pa_reconstruct(pa_forward(p0,dx,c,t,[],0),dx,c,t,nz,64); % periodic = infinite line
assert(max(abs(r(:,32)-p0(:,32))) < 0.02,'exact inversion for an infinite line %g',max(abs(r(:,32)-p0(:,32))));
S = [1 0.2; 0.7 0.5; 0.3 1]; q = rand(4,5,2); A = reshape(reshape(q,[],2)*S.',4,5,3); assert(max(abs(unmix(A,S)-q),[],'all') < 1e-10,'unmixing');
disp('PASS photoacoustic-2d-simulator');
