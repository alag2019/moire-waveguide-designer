function s = moire_waveguide(p)
%MOIRE_WAVEGUIDE  Waveguide whose side walls carry two slightly different periods.
%   half width = w/2 + e1*cos(2*pi*x/A) + e2*cos(2*pi*x/(r*A)),  r = R/(R-1)
%   p.w mean width, p.A short period, p.R integer (supercell = R*A), p.e1, p.e2
%   half-width amplitudes, p.ncell supercells, p.Lext straight ends, p.nper samples
%   per period (24). All lengths in um.
%   s.x, s.width along the guide, s.poly closed polygon, s.L grating length
if ~isfield(p,'nper'), p.nper = 24; end
L = p.ncell*p.R*p.A; n = p.ncell*p.R*p.nper+1; x = linspace(-L/2,L/2,n).'; r = p.R/(p.R-1);
h = p.w/2+p.e1*cos(2*pi*x/p.A)+p.e2*cos(2*pi*x/(r*p.A)); assert(all(h > 0),'side walls cross: reduce e1 + e2');
s.x = x; s.width = 2*h; s.L = L; X = [-L/2-p.Lext; -L/2; x; L/2; L/2+p.Lext]; Y = [p.w/2; p.w/2; h; p.w/2; p.w/2]; s.poly = [X Y; flipud([X -Y])]; s.poly(end+1,:) = s.poly(1,:);
end
