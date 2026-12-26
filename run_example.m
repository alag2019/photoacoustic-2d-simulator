% Two absorbers (model spectra) below a detector line: simulate, image, unmix.
clear; close all; nz = 100; nx = 160; dx = 25e-6; c = 1500; [X,Z] = meshgrid((1:nx)*dx*1e3,(1:nz)*dx*1e3); C(:,:,1) = double(hypot(X-1.4,Z-0.8) < 0.15); C(:,:,2) = double(hypot(X-2.6,Z-1.4) < 0.2);
S = [1 0.2; 0.7 0.5; 0.3 1; 0.1 0.6]; fl = exp(-Z/1.5); t = (0:399)*8e-9; R = zeros(nz,nx,4); rng(1);                      % rows of S: wavelengths; fl: light decay
for w = 1:4, p0 = 0.2*fl.*(S(w,1)*C(:,:,1)+S(w,2)*C(:,:,2)); s = pa_forward(p0,dx,c,t); if w == 1, s1 = s; end, R(:,:,w) = pa_reconstruct(s+2e-4*randn(size(s)),dx,c,t,nz)./(0.2*fl); end
U = unmix(R,S); figure('Color','w','Position',[80 80 1000 300]); T = {'signals, wavelength 1','reconstruction, wavelength 1','absorber 1','absorber 2'}; D = {s1,R(:,:,1),U(:,:,1),U(:,:,2)};
for i = 1:4, subplot(1,4,i); if i == 1, imagesc(X(1,:),t*1e6,D{i}); ylabel('t (\mus)'); else, imagesc(X(1,:),Z(:,1),D{i}); axis image; ylabel('depth (mm)'); end, title(T{i}); xlabel('x (mm)'); end
saveas(gcf,'example.png'); m1 = C(:,:,1) > 0; m2 = C(:,:,2) > 0; u = U(:,:,1); v = U(:,:,2); fprintf('contrast in the right / wrong image: absorber 1 %.2f / %.2f, absorber 2 %.2f / %.2f\n',mean(u(m1)),mean(v(m1)),mean(v(m2)),mean(u(m2)));
