function [s, z] = ORA(type,alpha,min,max,res,optim,t)

% OUSTALOUP RECURSIVE APPROXIMATION
% 
% L'Aproximació recursiva d'Oustaloup genera una aproximació
% de l'operador Laplacià fraccionari (s^alpha) a través
% d'una sèrie de pols i zeros enters que repliquen la resposta
% en freqüència d'aquest.
%
% - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - -
% 
%  [s, z] = ORA(type,alpha,min,max,res,optim,t)
% 
% = = = = = = = = = = = = = = SORTIDES = = = = = = = = = = = = = = = = = =
% 
% s:        Retorna l'aproximació del Pol o Zero amb les especificacions
%           corresponents en el domini de Laplace.
%
% - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - -
% 
% z:        Retorna l'aproximació del Pol o Zero amb les especificacions
%           corresponents en el domini de Z.
%
% - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - -
%
% Bode:     Addicionalment, la funció retorna un diagrama de Bode per
%           facilitar la verificació.
% 
% = = = = = = = = = = = = = = ENTRADES = = = = = = = = = = = = = = = = = =
% 
% type:     Comportament de l'aproximació
%           - Pol: "pole"
%           - Zero: "zero"
%
% - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - -
% 
% alpha:    Pendent del Pol o Zero. Alpha ha de ser sempre positiva.
%           - Pol: -20*alpha dB/dècada
%           - Zero: 20*alpha dB/dècada
%
% - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - -
% 
% min:      Extrem de freqüència mínima de l'aproximació.*
% 
% max:      Extrem de freqüència màxima de l'aproximació.*
% 
%           *La freqüència de tall desitjada equival a:
%            sqrt(max*min)
%
% - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - -
%
% res:      Resolucioó de l'aproximació.
%           - Nombre de termes que formaran la sèrie. Quant major sigui
%             el nombre de termes, millor serà l'aproximació*
% 
%           *Un gran nombre de termes pot afectar el comportament de
%            l'aproximació en z.
%
% - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - -
%
% optim:    Optimització de la sèrie.
%           - "none": utilitza tots els termes de la sèrie.*
%           - "half": utilitza només els termes útils de la sèrie
%                     que afecten a l'aproximació.**
%           
%           *Recomanat quan es vol obtenir l'aproximació completa de
%            s^alpha o un pol o zero complet. Més restrictiu.
%          **Recomanat quan es vol obtenir una aproximació
%            amb menys termes i de menor ordre. Més permissiu.
%
% - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - -
% 
% t:        Temps de mostreig de discretització.
%           - La discretització utilitza el mètode Tustin.
%

% = = = = = = = = = = = = = = = = = = = = = = = = = = = = = = = = = = = = =

    syms s z
    cutoff = sqrt( max*min );       % Troba la freqüència de tall
    W = sqrt( max/min );

    gain = max^alpha;       % Troba el guany total

    if optim == "none"      % Sense optimització, tots els termes
        init = 1;
    elseif optim == "half"      % Amb optimització, termes útils
        init = floor( res/2 );
    end

    series = 1;     % Calcula la sèrie
    for i = init:1:res
        series = series*( s + ( min*W^( ( 2*i-1-alpha )/res ) ) )/( s + ( min*W^( ( 2*i-1+alpha )/res ) ) );
    end

    if type == "pole"       % En cas de pol el situa al denominador
        Full = 1/(( gain*series )/( cutoff^alpha ) + 1 );
    elseif type == "zero"       % En cas de zero el situa al numerador
        Full = ( gain*series )/( cutoff^alpha ) + 1;
    end

    [ num_s, den_s ] = numden( simplifyFraction( Full, "expand", true ));   % Extreu coeficients de la funció
    num_s = sym2poly( num_s ); den_s = sym2poly( den_s );

    s = tf( num_s, den_s );     % Genera la funció de transferència
    z = c2d( s, t, "tustin" );      % Discretitza la funció de transferència amb el mètode "tustin"

    opts = bodeoptions('cstprefs');     % Configura la figura
    opts.Title.String = sprintf('Diagrames de Bode per \\alpha = %.2f', alpha);
    opts.YLabel.String = ["Magnitud" "Fase"];
    opts.XLabel.String = "Freqüència";

    figure
    bodeplot( s, z, opts)       % Mostra el diagrama de Bode
    grid on
    legend( "F(s)", "F(z)", "Location", "north" )

    format long
    Laplace_Numerator = s.Numerator     % Mostra els coeficients de les funcions
    Laplace_Denominator = s.Denominator

    Z_Numerator = z.Numerator
    Z_Denominator = z.Denominator
end