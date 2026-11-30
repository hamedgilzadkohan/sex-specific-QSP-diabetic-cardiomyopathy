function C = cmap(n)
%QSP.CMAP  Colorblind-safe sequential colormap (cividis-like, dark blue to yellow).
if nargin < 1, n = 256; end
anchors = [  0  34  78;
            62  76 108;
           124 123 120;
           188 175 111;
           253 231  55] / 255;
x = linspace(0, 1, size(anchors,1));
xi = linspace(0, 1, n);
C = [interp1(x, anchors(:,1), xi)', interp1(x, anchors(:,2), xi)', interp1(x, anchors(:,3), xi)'];
end
