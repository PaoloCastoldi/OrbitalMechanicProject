function [r,v] = kep2car(a,e_norm,i,RAAN,ArgP,theta,mu)

%           Transformation of the State vector in the Orbital/Keplerian Elements
%           Inputs: 
%[1x1]          a : semi-major axis [km]
%[1x3]          e_vect : vector of eccentricity 
%[1x1]          e : norm of eccentricity
%[1x1]          i : inclination angle [rad]
%[1x1]          RAAN : Right Ascension of Ascending Node [rad]
%[1x1]          ArgP : Argument of Pericentre [rad]
%[1x1]          Theta : True Anomaly [rad]
%[1x1]          mu : gravitational parameter [km^3/s^2]
%           Outputs:
%[1x3]          R : Position Vector [km]
%[1x3]          V : Velocity Vector [km/s]
%           Contributor:
%               Alessandro Castelanelli Oddo
%           Version:
%               11/10/23 : First Version
% -------------------------------------------------------------------------

% Rotation Matrix
R_RAAN = [cos(RAAN) sin(RAAN) 0 ; -sin(RAAN) cos(RAAN) 0; 0 0 1];
R_i = [1 0 0 ; 0 cos(i) sin(i) ; 0 -sin(i) cos(i)];
R_ArgP = [cos(ArgP) sin(ArgP) 0 ; -sin(ArgP) cos(ArgP) 0 ; 0 0 1];
R = R_RAAN' * R_i' * R_ArgP';
% Vectors in Perifocal Frame
p = a*(1 - e_norm^2);
r =  p/(1 + e_norm*cos(theta)) * [cos(theta) sin(theta) 0];
v = sqrt(mu/p) * [-sin(theta) (e_norm + cos(theta)) 0];
% Vectors in Geocentric frame
r = (R * r');
v = (R * v');

end
