function write_gds(file,cellname,poly,layer)
%WRITE_GDS  Minimal GDSII writer: closed polygons (um) on one layer, 1 nm grid.
if nargin < 4, layer = 1; end
f = fopen(file,'w','ieee-be'); assert(f > 0,'cannot open %s',file); done = onCleanup(@() fclose(f));
c = clock; t = [c(1) c(2:5) floor(c(6))]; %#ok<CLOCK>
rec(f,0,2,600); rec(f,1,2,[t t]); str(f,2,'LIB'); rec8(f,3,[1e-3 1e-9]);
rec(f,5,2,[t t]); str(f,6,cellname);
for i = 1:numel(poly)
    xy = round(poly{i}*1000).'; assert(size(xy,2) <= 8190,'polygon has too many points');
    rec(f,8,0,[]); rec(f,13,2,layer); rec(f,14,2,0);
    fwrite(f,4+4*numel(xy),'uint16'); fwrite(f,[16 3],'uint8'); fwrite(f,xy(:),'int32');
    rec(f,17,0,[]);
end
rec(f,7,0,[]); rec(f,4,0,[]);
end
function rec(f,id,type,d)
fwrite(f,4+2*numel(d),'uint16'); fwrite(f,[id type],'uint8'); fwrite(f,d,'int16');
end
function str(f,id,s)
if mod(numel(s),2), s(end+1) = char(0); end
fwrite(f,4+numel(s),'uint16'); fwrite(f,[id 6],'uint8'); fwrite(f,s,'uint8');
end
function rec8(f,id,v)
fwrite(f,4+8*numel(v),'uint16'); fwrite(f,[id 5],'uint8');
for x = v                                  % GDSII 8-byte real: base-16 exponent, 56-bit mantissa
    e = 0; while x >= 1, x = x/16; e = e+1; end
    while x < 1/16, x = x*16; e = e-1; end
    m = round(x*2^56); b = zeros(1,7);
    for j = 7:-1:1, b(j) = mod(m,256); m = floor(m/256); end
    fwrite(f,[64+e b],'uint8');
end
end
