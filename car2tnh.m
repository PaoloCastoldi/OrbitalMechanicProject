function acc = car2tnh(acc_eci, rr,vv, p, v, e, th, method)
   
% car2tnh(acc_eci, rr, vv, p, v, e, th, method)
% 
% PROTOTYPE:
% function acc = car2tnh(acc_eci, rr, vv, p, v, e, th, 'TNH')
%
% DESCRPTION:
% This function transforms the acceleration vector from the Earth-Centered 
% Inertial (ECI) frame to either the Tangential-Normal- Out of plane spacecraft (TNH) 
% frame or the Radial-Tangential-Horizontal (RSW) frame.
% 
% INPUTS:
%  acc_eci: Acceleration vector in the Earth-Centered Inertial (ECI) frame [km/s^2]
%  rr: Position vector [km]
%  vv: Velocity vector [km/s]
%  p: Semi-latus rectum
%  v: Velocity magnitude [km/s]
%  e: Eccentricity of the orbit [-]
%  th: True anomaly [deg]
%  method: Reference frame for transformation ('TNH' or 'RSW').
% 
% OUTPUTS:
%  acc: Transformed acceleration vector based on the specified method [km/s^2]
%
% AUTHOR:
%   Silvia Di Chiara - December 2023
% -------------------------------------------------------------------------

    
    tt = vv/norm(vv);                 % Tangent  unit vector
    hhv = cross(rr,vv);                % Normal   unit vector
    h = norm(hhv);
    hh = hhv/h;
    nn = cross(hh,tt);

    % Rotation matrix from car to TNH frame
    Rot2tnh = [tt nn hh];
    acc_tnh = Rot2tnh' * acc_eci;
    acc_t = acc_tnh(1);
    acc_n = acc_tnh(2);
    acc_h = acc_tnh(3);

    Rot2srw = [e*sin(th), -(1+e*cos(th));
              1+e*cos(th), e*sin(th)];

    acc_tn=[acc_t; acc_n];
    
    acc_rs = h/(p*v)* Rot2srw *acc_tn;

    if strcmp(method, 'TNH')
        acc = acc_tnh;
    elseif strcmp(method, 'RSW')
        acc = [acc_rs(1); acc_rs(2); acc_h];
    end

end

