function a = repeating_groundtrack(k, m)

% Repeating_groundtrack.m
% 
% PROTOTYPE:
%   out = astro_constants(k,m)
%
% DESCRIPTION:
% Returns a scalar value, corresponding to the semi major axis a 
% to have repeating ground tracks given the satellite revolutions and the 
% the planet's revolutions.
%
% INPUT:
%   k : Revolutions of satellite [-]
%   m : Rotation of the planet [-]
%
% OUTPUT:
%   a : semimajor axis corresponding to repeating Ground Tracks [km]
%
% AUTHOR:
%   Silvia Di Chiara, October 2023
% -------------------------------------------------------------------------

    % Constants
    mu = astroConstants(13);
    omega_e = deg2rad(15.04)/3600; %[rad/s] 
    EarthOrbitPeriod = 2*pi/omega_e; % Earth's rotation period in seconds

    % Calculate the time period of one satellite revolution
    T_s = (EarthOrbitPeriod)* m / k;

    % Calculate the semi-major axis (a) using Kepler's third law
    a = (T_s^2 * mu / (4 * pi^2 ))^(1/3); %[km]
 
end
