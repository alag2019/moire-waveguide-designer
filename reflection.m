function [R,T] = reflection(s,tab,ng,lam0,lam)
%REFLECTION  Estimated spectrum from the local effective index and transfer matrices.
%   tab rows [width neff] at wavelength lam0, ng group index; lam wavelengths (um)
%   Good for shallow corrugations; radiation loss and mode conversion are ignored.
w = 0.5*(s.width(1:end-1)+s.width(2:end)); d = diff(s.x); n0 = interp1(tab(:,1),tab(:,2),w,'pchip','extrap'); na = interp1(tab(:,1),tab(:,2),mean(w),'pchip'); sl = (ng-na)/lam0;
m11 = ones(size(lam)); m22 = m11; m12 = 0*lam; m21 = m12; no = na-(lam-lam0)*sl;
for j = 1:numel(d)
    n = n0(j)-(lam-lam0)*sl; q = 2*pi*n.*d(j)./lam; c = cos(q); u = 1i*sin(q); a = m11.*c+m12.*u.*n; b = m11.*u./n+m12.*c; m11 = a; m12 = b; a = m21.*c+m22.*u.*n; b = m21.*u./n+m22.*c; m21 = a; m22 = b;
end
D = no.*m11+no.^2.*m12+m21+no.*m22; T = abs(2*no./D).^2; R = abs((no.*m11+no.^2.*m12-m21-no.*m22)./D).^2;
end
