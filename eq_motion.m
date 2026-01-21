function ds = eq_motion(t, y, mu, method,AM)

% eq_motion(t, y, mu, method)
% 
% PROROTYPE:
% ds = eq_motion(t, y0, mu, 'gauss')
%
% DESCRIPTION:
% This function computes the equations of motion for an orbiting body under 
% the influence of forces. It supports two methods for representing the 
% orbital state: Cartesian coordinates ('cart') and Keplerian orbital elements 
% ('gauss'). Perturbing forces such as J2 gravity perturbations and solar 
% radiation pressure (SRP) are taken into account.
% 
% INPUTS:
%  t: Time parameter
%  y: State vector containing either Cartesian coordinates or Keplerian elements
%  mu: Gravitational parameter of the central body [km^3/s^2]
%  method: Method for representing the orbital state 
%          cart: cartesian representation     
%          gauss: representation through the Gaussian equation
%  AM : effective satellite projected area to total satellite mass ratio
%  [m^2/kg]
% 
% OUTPUTS:
%  ds: Derivatives of the state vector, accounting for gravitational forces and perturbations.
%
% AUTHOR:
%   Silvia Di Chiara, December 2023
% -------------------------------------------------------------------------


switch method
    case 'cart'
        rr = y(1:3)';
        vv = y(4:6)';        
    case 'gauss'
        a  = y(1);   e  = y(2);   i  = y(3);
        OM = y(4);   om = y(5);   th = y(6);
        [rr,vv]= kep2car(a,e,i,OM, om, th,mu);
        y = [rr ; vv];
    otherwise
        warning(sprintf('Method: NOT FOUND!', method))
end

acc_car = accvector(t, y, mu, 'J2', 'SRP',AM);
r = norm(rr);
v = norm(vv);
Re = astroConstants(23);
% Set the derivatives of the state
if strcmp(method, 'cart')
    x=rr(1);
    y=rr(2);
    z=rr(3);
    ds = [  vv(1)                   ;
            vv(2)                   ;
            vv(3)                   ;
            -mu/r^3 * x  +  acc_car(1) ;
            -mu/r^3 * y  +  acc_car(2) ;
            -mu/r^3 * z  +  acc_car(3)];

elseif strcmp(method, 'gauss')
    % Variation of orbital elements:
    b = a * sqrt(1-e^2);
    p = b^2/a;
    r = p / (1+e*cos(th));
    v_1 = sqrt(2*mu/r - mu/a);
    n = sqrt(mu/a^3);
    h = n*a*b;
    th_star = th + om;
   
    acc = car2tnh(acc_car, rr, vv, p,v_1, e, th, 'TNH');
    a_1 = acc(1);  
    a_2 = acc(2);  
    a_3 = acc(3);

    a_dot  = 2*a^2*v_1/mu * a_1;
    e_dot  = 1/v_1* ( 2*(e+cos(th))*a_1 - r/a*sin(th)*a_2 );
    i_dot  = r*cos(th_star)/h * a_3;
    OM_dot = r*sin(th_star)/(h*sin(i)) * a_3; 
    om_dot = 1/(e*v_1) * ( 2*sin(th)*a_1 + (2*e + r/a*cos(th))*a_2 ) - r*sin(th_star)*cos(i)/(h*sin(i))*a_3;
     th_dot = h/r^2 - 1/(e*v_1) * (2 * sin(th) * a_1 + (r/a * cos(th) + 2*e) * a_2); 

    % Set the derivatives of the state
    ds = [  a_dot ;
        e_dot ;
        i_dot ;
        OM_dot;
        om_dot;
        th_dot];
 
end
