function [a,e_vect,e_norm,i,RAAN,ArgP,theta] = car2kep(R, V, mu)

%           Transformation of the State vector in the Orbital/Keplerian Elements
%           Inputs: 
%[1x3]          R : Position Vector [km]
%[1x3]          V : Velocity Vector [km/s]
%[1x1]          mu : gravitational parameter [km^3/s^2]
%           Outputs:
%[1x1]          a : semi-major axis [km]
%[1x3]          e_vect : vector of eccentricity  
%[1x1]          e_norm : norm of eccentricity
%[1x1]          i : inclination angle [deg]
%[1x1]          RAAN : Right Ascension of Ascending Node [deg]
%[1x1]          ArgP : Argument of Pericentre [deg]
%[1x1]          Theta : True Anomaly [deg]
%           Contributor:
%               Alessandro Castelanelli Oddo
%           Version:
%               11/10/23 : First Version
%--------------------------------------------------------------------------
%   Separation of State Vector

normR = norm(R);
normV = norm(V);
%   Radial Velocity
v_r = dot(V,R)/normR;
% Semi-major axis 
a = 1/( 2/norm(R) - dot(V,V)/mu );
%   Angular Momentum
h = cross(R,V);
normh = norm(h);
%   Inclination Angle
i = acosd(h(3)/normh);
%   Node Line
if i == 0
    N = [1 0 0]; % Convention
    normN = norm(N);
else
    N = cross([0 0 1],h);
    normN = norm(N);
end
%   Right Ascension of Ascending Node
if i == 0
    RAAN = 0; % Convention
else
    if N(2)>= 0
        RAAN = acosd(N(1)/normN);
    elseif N(2)<0
        RAAN = 360 - acosd(N(1)/normN);
    end
end
%   Eccentricity
e_vect = cross(V,h)/mu - R/normR;
e_norm = norm(e_vect);
if e_norm < 1e-7
    e_vect = [0 0 0] ;
    e_norm = 0;
end
%   Argument of Pericentre
if e_norm == 0
    ArgP = 0 ;
else
    if e_vect(3) >= 0
        ArgP = acosd(dot(N,e_vect)/(normN*e_norm));
    elseif e_vect(3) < 0
        ArgP = 360 - acosd(dot(N,e_vect)/(normN*e_norm));
    end
end
%   True Anomaly
if e_norm == 0
    if i > 0
        if R(3) >= 0
            theta = acosd(dot(N,R)/(normN*normR));
        else
            theta = 360 - acosd(dot(N,R)/(normN*normR));
        end
    elseif i < 0
        if R(3) <= 0
            theta = acosd(dot(N,R)/(normN*normR));
        else
            theta = 360 - acosd(dot(N,R)/(normN*normR));
        end
    else
        if V(1) <= 0
            theta = acosd(dot(N,R)/(normN*normR));
        else
            theta = 360 - acosd(dot(N,R)/(normN*normR));
        end
    end
else
    if v_r >= 0
        theta = acosd(dot(e_vect,R)/(e_norm*normR));
    elseif v_r < 0
        theta = 360 - acosd(dot(e_vect,R)/(e_norm*normR));
    end
end
