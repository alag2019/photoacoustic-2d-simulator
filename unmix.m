function c = unmix(A,S)
%UNMIX  Non-negative absorber amounts from multi-wavelength absorption images.
%   A size [nz nx nw]; S size [nw ncomp], absorption spectrum of each component
[nz,nx,nw] = size(A); a = reshape(A,[],nw).'; c = max(S\a,0); bad = find(any(S\a < 0)); for i = bad, c(:,i) = lsqnonneg(S,a(:,i)); end, c = reshape(c.',nz,nx,[]);
end
