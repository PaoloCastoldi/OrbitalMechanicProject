function [alpha, delta, l, m, n] = car2RA_Dec(rr_mat)

% PROTOTYPE:
%   car2RA_Dec(rr_mat)
%
% DESCRIPTION:
% CAR2RA_DEC Convert Cartesian coordinates to Right Ascension and Declination
%
% INPUT:
%   rr_mat: Cartesian position vector [x, y, z] or a matrix of such vectors
%
% OUTPUT:
%   alpha: Right Ascension [rad].
%   delta: Declination [rad].
%   l, m, n: Direction cosines.  
%
% AUTHOR:
%   Silvia Di Chiara & Paolo Castoldi, October 2023
% -------------------------------------------------------------------------
    l = zeros(size(rr_mat,1),1);
    m = zeros(size(rr_mat,1),1);
    n = zeros(size(rr_mat,1),1);
    delta = zeros(size(rr_mat,1),1);
    alpha = zeros(size(rr_mat,1),1);

for k = 1: size(rr_mat,1)
    xx = rr_mat(k,1);  yy = rr_mat(k,2);  zz = rr_mat(k,3);
    rr = norm(rr_mat(k,:));% vecnorm() calculates column-wise norm, but it's needed as row-wise
    l(k) = xx/rr;     m(k) = yy/rr;    n(k) = zz/rr;
    delta(k) = asin(n(k));
    alpha(k) = acos(l(k)/cos(delta(k)));
    if m(k) <= 0
    alpha(k) = 2*pi - alpha(k);
    end
end

end
