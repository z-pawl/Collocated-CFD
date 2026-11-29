% MOGENSENSMR Models the steam methane reforming reaction on a Ni-YSZ SOFC anode using the intrinsic
% reaction rate of Mogensen et al. (2014), J. Chem., Article ID 710391, Eq. (9).
% The paper only provides the SMR rate;
classdef MogensenSMR < ChemicalReactionSubcomponent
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

        k0 double = 100         % Pre-exponential factor [mol/(g*s*Pa)]
        E_a double = 195000     % Activation energy [J/mol]
        K_CO0 double = 4.6e-7   % Pre-exponential factor of the CO inhibition term [1/Pa]
        E_CO double = 32000     % Adsorption energy of CO [J/mol]

        w_cat (:,:) double      % Catalyst (anode material) density [g/m^3]
    end

    methods
        % Constructor
        function obj = MogensenSMR(species_manager, flow, energy, w_cat, tol, relaxation_factor)
            arguments
                species_manager (1,1) SpeciesManagerComponent
                flow (1,1) FlowComponent
                energy (1,1) EnergyComponent
                w_cat (:,:) double
                tol (1,1) double {mustBeNonnegative} % Convergence criteria [-]
                relaxation_factor (1,1) % Relaxation factor [-]
            end
            obj = obj@ChemicalReactionSubcomponent(species_manager, tol, relaxation_factor);

            obj.flow = flow;
            obj.energy = energy;
            obj.w_cat = w_cat;
        end

        % Calculates the reaction rate using current properties
        function reaction_rate = calculate_reaction_rate(obj)
            % R_st = w_cat * k0 * exp(-E_a/(R*T)) * p_ch4 * (1 - Q/K) / (1 + K_CO0*exp(E_CO/(R*T))*p_co)^2 [mol/(m^3*s)]
            % Q/K = p_co * p_h2^3 / (K * p_ch4 * p_h2o), pressures in the equilibrium term in bar, K [-]
            % so that p_ch4 * (1 - Q/K) = p_ch4 - p_co * p_h2^3 / (K * p_h2o)  (no division by p_ch4)
            Rg = obj.species_manager.R;
            T = obj.energy.temp;
            X = KineticsUtils.mole_fractions(obj.species_manager, ["CH4", "H2O", "CO", "H2"]);

            p_pa = obj.flow.p;
            pCH4 = p_pa .* X.CH4; % [Pa]
            pCO = p_pa .* X.CO;   % [Pa]
            pH2O_bar = max(1e-5 * p_pa .* X.H2O, eps);
            pCO_bar = 1e-5 * pCO;
            pH2_bar = 1e-5 * p_pa .* X.H2;

            K = KineticsUtils.equilibrium_constant(obj.delta_G0r, T, Rg); % [bar^2]
            % driving = pCH4 - 1e5 * pCO_bar .* pH2_bar .^ 3 ./ (K .* pH2O_bar); % [Pa]
            driving = pCH4 * (1 - pCO_bar .* pH2_bar .^ 3 ./ (K .* pH2O_bar .* (pCH4 * 1e-5))); % [Pa]

            inhibition = (1 + obj.K_CO0 .* exp(obj.E_CO ./ (Rg .* T)) .* pCO) .^ 2;

            reaction_rate = obj.w_cat .* obj.k0 .* exp(-obj.E_a ./ (Rg .* T)) .* driving ./ inhibition; % [mol/(m^3*s)]
        end
    end
end
