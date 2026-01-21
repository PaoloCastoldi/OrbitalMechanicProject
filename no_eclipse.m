function no_eclipse = no_eclipse(rr_sc,rr_sun)
% DESCRIPTION:
%           Determine if the first object is in eclipse with respect to the
%           Sun
%           Inputs: 
%[3x1]         rr_sc = position vector of the first object in ECI frame
%[3x1]         rr_sun = position vector of the Sun in ECI frame   
%           Outputs:
%[1x1]          no_eclipse = 1 if there is no eclipse, 0 otherwise;
%
%           Contributor:
%               Paolo Castoldi
%           Version:
%               30/12/23 : First Version
Re = astroConstants(23);
r_sc = norm(rr_sc);
r_sun = norm(rr_sun);

% Angle between Sun and spacecraft;
phi = acosd(dot(rr_sc,rr_sun)/r_sc/r_sun);

% Angle between spacecraft position and the radial to point of tangency
% with the Earth;
phi_sc = acosd(Re/r_sc);

% Angle between Sun position and the radial to point of tangency
% with the Earth;
phi_sun = acosd(Re/r_sun);

% Line from Sun to spacecraft intersect Earth;
if phi_sc + phi_sun <= phi
    no_eclipse = 0; % The spacecraft is in eclipse
else
    no_eclipse = 1; % the spacecraft is not in eclipse
end
end