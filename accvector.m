function acc_car = accvector(t, y, mu, perturbation1, perturbation2,am)

% accvector(t, y, mu, perturbation1, perturbation2)
%
% PROTOTYPE:
% acc_car = accvector(t, y0, mu, 'J2', 'SRP')
% 
% DESCRIPTI0N:
% `accvector` computes the acceleration vector for an orbiting body, 
% incorporating perturbations. Perturbations considered include the J2 
% gravity perturbation and Solar Radiation Pressure (SRP). The function 
% provides flexibility by allowing users to specify which perturbations to include.
% 
% INPUTS:
%  t: Time parameter.
%  y: State vector containing position and velocity information
%  mu: Gravitational parameter of the central body [km^3/s^2]
%  perturbation1: Type of perturbation to include ('J2').
%  perturbation2: Type of perturbation to include ('SRP').
%  AM: Effective satellite projected area to total satellite mass ratio
%  [m^2/kg]
% 
% OUTPUTS:
%  acc_car: Acceleration vector in Cartesian coordinates [km/s^2]
%
% AUTHOR:
%   Silvia Di Chiara - December 2023
% -------------------------------------------------------------------------

mu_s = astroConstants(4);
pSR = 4.5*1e-9; % SRP at 1AU
Re = astroConstants(23); %[km]
J2 = 0.00108263;
cR = 1.0; 
AM = am; %[m^2/kg]
eps = deg2rad(23.30); %[rad]

% Divide the state vector into position and velocity
rr = y(1:3);
vv = y(4:6);        

% Distance from the primary
r = norm(rr);
x=rr(1);
y=rr(2);
z=rr(3);

if perturbation1 == 'J2'
    kJ2 = 1.5 * J2* mu * Re^2/r^4;
    a_J2_x = kJ2 * x/r*(5*z^2/r^2-1);
    a_J2_y = kJ2 * y/r*(5*z^2/r^2-1);
    a_J2_z = kJ2 * z/r*(5*z^2/r^2-3);
end

R_eci = [1 0 0 ; 0 cos(eps) -sin(eps) ; 0 sin(eps) cos(eps)];
% Solar Radiation Pressure Perturbation
date = [2023,6,1,12,0,0];
mjd2000 = date2mjd2000(date) + t/86400;

if perturbation2 == 'SRP'
    kep = uplanet(mjd2000, 3);
    [RR, ~] = kep2car(kep(1), kep(2), kep(3), kep(4), kep(5), kep(6), mu_s); % Position vector in Sun-centered ecliptic system
% A rotation of RR1 from Sun-centered ecliptic to ECI frame is needed in order
% to find the position of the s/c wrt the Sun in the ECI frame;
    RREC = R_eci * RR; %Earth-Sun vector rotated to ECI
    rrSSC = RREC(:) + rr(:);
    rSSC = norm(rrSSC);

    % Imposing eclipse condition or not;

    no_e = no_eclipse(rr(:),RREC);
    a_SRP = no_e*pSR*(astroConstants(2)^2/rSSC^2)*cR*(AM);
    a_SRPx = -a_SRP*rrSSC(1)/rSSC;
    a_SRPy = -a_SRP*rrSSC(2)/rSSC;
    a_SRPz = -a_SRP*rrSSC(3)/rSSC;
end

acc_car = [a_J2_x + a_SRPx, a_J2_y + a_SRPy, a_J2_z + a_SRPz ]' ;
    
end

