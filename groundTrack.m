
function [alpha, delta, lon, lat] = groundTrack(rr0,vv0,   greenwich0,   n_orb,  mu, perturbedMotion,AM)

% groundTrack.m 
%
% PROTOTYPE:
%   groundTrack(r0,v0,greenwich0, n_orb,mu, 1)
%
% DESCRIPTION:
% This functions allows you to plot a ground track parameters for an orbit
%
% INPUT:
%   rr0:  Initial position vector [km]
%   vvo : Initial velocity vector [km/s]
%   greenwich0 : Initial Greenwich Sidereal Time [rad].
%   n_orb: Number of orbits for which to compute the ground track
%   mu: Gravitational parameter of the central body [km^3/s^2]
%   PerturbatedMotion: [1] if perturbations are considered
%                      [0] if perturbations are not considered
%   AM: effective satellite projected area to total satellite mass ratio
%   [m^2/kg]
%
% OUTPUT:
%       alpha: Azimuthal angle [rad]
%       delta: Declination angle [rad]
%       lon: Longitude [rad]
%       lat: Latitude [rad]
%    
% AUTHOR:
%   Silvia Di Chiara, October 2023
% -------------------------------------------------------------------------

    om_E = (2*pi + 2*pi/365.26) / (24*3600);

    [a,~,~,~,~,~] = car2kep(rr0,vv0,mu);


    % Initial conditions
    y0 = [rr0(:); vv0(:)];

    % Integration timespan
    time_step = 10;
    T = 2*pi*sqrt(a^3/mu);
    t_span = 0: time_step : n_orb*T;

    % Set integration options
    options = odeset( 'RelTol', 1e-13, 'AbsTol', 1e-14 );


    % Perform the integration
    if perturbedMotion == 1
        [~, Y] = ode113( @(t,y) eq_motion(t, y, mu, 'cart',AM), t_span, y0, options);
    else
        [~, Y] = ode113( @(t,y) ode_2bp(t, y, mu), t_span, y0, options );
    end

    rr_mat = Y(:,1:3);
    [alpha, delta, l, m, ~] = car2RA_Dec(rr_mat);

    thetaG_vect = wrapTo2Pi( greenwich0 - om_E*t_span );

    lon = rad2deg( wrapTo2Pi( atan2(m,l) + thetaG_vect' ) - pi) ; 
    lat = rad2deg( delta ); 
end

