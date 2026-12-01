% KINETICSUTILS Shared helper functions for the kinetic reaction subcomponents.
classdef KineticsUtils
    methods (Static)
        % Mole fractions [-] of the requested species, computed from mass fractions.
        % X_i = (Y_i/M_i) / sum_j(Y_j/M_j); the molar mass units cancel out.
        function X = mole_fractions(species_manager, names)
            sp = species_manager.species;
            ks = string(keys(sp));
            n_total = 0;
            for i = 1:numel(ks)
                s = sp(ks(i));
                n_total = n_total + s.Y ./ s.M;
            end
            X = struct();
            for i = 1:numel(names)
                s = sp(names(i));
                X.(names(i)) = (s.Y ./ s.M) ./ max(n_total, eps);
            end
        end

        % Equilibrium constant [-] (reference pressure 1 bar) from a standard Gibbs free energy change polynomial
        function K = equilibrium_constant(delta_G0r, T, R)
            K = exp(-polyval(delta_G0r, T) ./ (R .* T));
        end

        % Xu & Froment (1989) reaction rates [mol/(g_cat*s)] of the three reactions:
        % r1: CH4 + H2O <-> CO + 3H2, r2: CO + H2O <-> CO2 + H2, r3: CH4 + 2H2O <-> CO2 + 4H2
        function [r1, r2, r3] = xu_froment_rates(species_manager, flow, energy, G0_smr, G0_wgs)
            Rg = species_manager.R; % [J/(mol*K)]
            T = energy.temp;        % [K]
            X = KineticsUtils.mole_fractions(species_manager, ["CH4", "H2O", "CO", "CO2", "H2"]);

            % Partial pressures [bar]
            p_bar = 1e-5 * flow.p;
            p_floor = 1e-5; % The rate expressions are singular for p_H2 = 0
            pCH4 = p_bar .* X.CH4;
            pH2O = p_bar .* X.H2O;
            pCO  = p_bar .* X.CO;
            pCO2 = p_bar .* X.CO2;
            pH2  = max(p_bar .* X.H2, p_floor);

            % Rate constants
            k1 = 4.225e15 * exp(-240100 ./ (Rg .* T)); % [kmol*bar^0.5/(kg*h)]
            k2 = 1.955e6  * exp(-67130  ./ (Rg .* T)); % [kmol/(kg*h*bar)]
            k3 = 1.020e15 * exp(-243900 ./ (Rg .* T)); % [kmol*bar^0.5/(kg*h)]

            % Adsorption constants
            K_CH4 = 6.65e-4 * exp(38280  ./ (Rg .* T)); % [1/bar]
            K_H2O = 1.77e5  * exp(-88680 ./ (Rg .* T)); % [-]
            K_CO  = 8.23e-5 * exp(70650  ./ (Rg .* T)); % [1/bar]
            K_H2  = 6.12e-9 * exp(82900  ./ (Rg .* T)); % [1/bar]

            % Equilibrium constants: K1 [bar^2], K2 [-], K3 = K1*K2 [bar^2]
            K1 = KineticsUtils.equilibrium_constant(G0_smr, T, Rg);
            K2 = KineticsUtils.equilibrium_constant(G0_wgs, T, Rg);
            K3 = K1 .* K2;

            DEN = 1 + K_CO .* pCO + K_H2 .* pH2 + K_CH4 .* pCH4 + K_H2O .* pH2O ./ pH2;

            % kmol/(kg*h)
            r1 = k1 ./ pH2 .^ 2.5 .* (pCH4 .* pH2O - pH2 .^ 3 .* pCO ./ K1) ./ DEN .^ 2;
            r2 = k2 ./ pH2        .* (pCO .* pH2O - pH2 .* pCO2 ./ K2)      ./ DEN .^ 2;
            r3 = k3 ./ pH2 .^ 3.5 .* (pCH4 .* pH2O .^ 2 - pH2 .^ 4 .* pCO2 ./ K3) ./ DEN .^ 2;

            % kmol/(kg*h) = mol/(g*h) -> mol/(g*s)
            r1 = r1 / 3600; r2 = r2 / 3600; r3 = r3 / 3600;
        end
    end
end
