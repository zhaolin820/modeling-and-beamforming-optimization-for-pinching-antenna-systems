function errors = generate_channel_error(p)
% Generate random free-space channel error directions for Fig. 12.
%
%   errors = generate_channel_error(p)
%
% Inputs
%   p - System parameters and sample settings from para_init.
%
% Outputs
%   errors - One matrix per layout, with antenna ports in rows and users
%            in columns. PASS and massive MIMO use all M*N ports. Conventional
%            MIMO uses the first N ports. Each scheme normalizes after selection.
%
% Author - Zhaolin Wang

validateattributes(p.numSamples,{'numeric'},{'scalar','integer','positive','finite'});

if ~isempty(p.sampleSeed)
    validateattributes(p.sampleSeed,{'numeric'},{'scalar','integer','>=',0,'<',2^32});
    state = rng;
    restore = onCleanup(@() rng(state)); %#ok<NASGU>
    % Use a different seed from the user locations.
    rng(mod(double(p.sampleSeed)+1,2^32),'twister');
end

% Draw the real and imaginary parts independently and uniformly on [-1,1].
% evaluate_csi normalizes the selected ports before applying each bound.
ports = p.M*p.N;
errors = complex(zeros(ports,p.K,p.numSamples));
for j = 1:p.numSamples
    errors(:,:,j) = (2*rand(ports,p.K)-1) + 1i*(2*rand(ports,p.K)-1);
end
end
