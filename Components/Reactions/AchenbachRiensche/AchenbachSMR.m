% ACHENBACHSMR Models the steam methane reforming reaction using the reaction rate developed by Achenbach & Riensche
% (1994), J. Power Sources 52(2), 283-288. The WGS reaction is assumed to be in equilibrium (WGSEquilibrium).
classdef AchenbachSMR < ChemicalReactionSubcomponent
    properties
        name = "SMR"
        stoichiometric_coefficients = dictionary("CH4", -1, "H2O", -1, "CO", 1, "H2", 3)

        % Reaction enthalpy [J/mol] - polynomial of temperature [K]
        delta_Hr = [-1.515651567024407e-09, 1.538155721897593e-05, -0.055034658100429, 80.715671242009880, 1.861716447722712e+05]
        % Reaction change of standard Gibbs free energy [J/mol] - polynomial of temperature [K]
        delta_G0r = [-5.726839566673235e-09, 3.112077001090684e-05, -0.064421568253950, -1.945144894332013e+02, 2.063669814811843e+05]

        % Dependencies
        flow FlowComponent {mustBeScalarOrEmpty}
        energy EnergyComponent {mustBeScalarOrEmpty}

        k0 double = 4274        % Pre-exponential factor [mol/(s*m^2*bar)]
        E_a double = 82000      % Activation energy [J/mol]

        a_cat (:,:) double      % Active catalyst surface area per unit volume [m^2/m^3]
    end

    methods
        % Constructor
        function obj = AchenbachSMR(species_manager, flow, energy, a_cat, tol, relaxation_factor)
            arguments
                species_manager (1,1) SpeciesManagerComponent
                flow (1,1) FlowComponent
                energy (1,1) EnergyComponent
                a_cat (:,:) double
                tol (1,1) double {mustBeNonnegative} % Convergence criteria [-]
                relaxation_factor (1,1) % Relaxation factor [-]
            end
            obj = obj@ChemicalReactionSubcomponent(species_manager, tol, relaxation_factor);

            obj.flow = flow;
            obj.energy = energy;
            obj.a_cat = a_cat;
        end

        % Calculates the reaction rate using current properties
        function reaction_rate = calculate_reaction_rate(obj)
            % R_st = a_cat * k0 * exp(-E_a/(R*T)) * p_ch4 * (1 - Q/K) [mol/(m^3*s)]
            % Q/K = p_co * p_h2^3 / (K * p_ch4 * p_h2o), p in bar, K [bar^2]
            % p_ch4 * (1 - Q/K) = p_ch4 - p_co * p_h2^3 / (K * p_h2o)
            Rg = obj.species_manager.R;
            T = obj.energy.temp;
            X = KineticsUtils.mole_fractions(obj.species_manager, ["CH4", "H2O", "CO", "H2"]);

            p_bar = 1e-5 * obj.flow.p;
            pCH4 = p_bar .* X.CH4;
            pH2O = max(p_bar .* X.H2O, eps);
            pCO = p_bar .* X.CO;
            pH2 = p_bar .* X.H2;

            K = KineticsUtils.equilibrium_constant(obj.delta_G0r, T, Rg); % [bar^2]
            driving = pCH4 - pCO .* pH2 .^ 3 ./ (K .* pH2O); % [bar]

            reaction_rate = obj.a_cat .* obj.k0 .* exp(-obj.E_a ./ (Rg .* T)) .* driving; % [mol/(m^3*s)]
        end
    end
end
