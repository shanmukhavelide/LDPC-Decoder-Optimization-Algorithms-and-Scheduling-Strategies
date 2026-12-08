%% demo_encoding_chain.m  -  bits -> LDPC encode -> BPSK -> AWGN -> LLR
%  Front half of the block diagram in the project presentation (slide 3),
%  exactly what the decoder will later receive. Uses the cropped NR code;
%  set code = 'gps' to use the GPS L1C code (needs gps_l1c_H.mat).
clear; clc; rng(3);
code = 'gps';                       % 'nr' or 'gps'
F    = 20000;                      % frames per Eb/N0 point
EbN0dB = 0:1:5;

switch code
  case 'nr'
    [H, ~, Z] = nr_cropped_H();
    K = size(H,2) - size(H,1);
    R = K / size(H,2);
    encode = @(S) nr_cropped_encode(S, H, Z);
    npunct = 2*Z;
  case 'gps'
    G = load('gps_l1c_H.mat');
    H = sparse(double(G.H));
    K = size(H,2) - size(H,1);  R = K / size(H,2);
    [P1, P2] = ru_parity_setup(G.A, G.B, G.C, G.D, G.E, G.T);   % IS-GPS-800 encoder
    encode = @(S) [S, mod(S*P1.',2), mod(S*P2.',2)];
    npunct = 0;
end
N = size(H,2);
Q = @(x) 0.5*erfc(x/sqrt(2));

ber_sim = zeros(size(EbN0dB));  ber_th = ber_sim;
for t = 1:numel(EbN0dB)
    sigma2 = 1 / (2 * R * 10^(EbN0dB(t)/10));     % unit-energy BPSK, Es/N0 = R*Eb/N0
    S  = randi([0 1], F, K);
    Cw = encode(S);                               % F x N codewords
    X  = 2*Cw - 1;                                % 0 -> -1, 1 -> +1  (as on the slide)
    Y  = X + sqrt(sigma2) * randn(size(X));       % AWGN
    L  = 2*Y / sigma2;                            % channel LLR, L>0  <=>  bit 1
    if npunct > 0, L(:,1:npunct) = 0; end         % punctured bits: no channel info
    keep = npunct+1:N;
    ber_sim(t) = mean(mean((L(:,keep) > 0) ~= Cw(:,keep)));
    ber_th(t)  = Q(sqrt(2 * R * 10^(EbN0dB(t)/10)));
    fprintf('Eb/N0 = %d dB : sigma^2 = %.4f, uncoded BER sim = %.4e, theory = %.4e\n', ...
            EbN0dB(t), sigma2, ber_sim(t), ber_th(t));
end

figure; semilogy(EbN0dB, ber_th, 'k-', EbN0dB, ber_sim, 'ro'); grid on;
xlabel('E_b/N_0 (dB)'); ylabel('Raw channel BER of coded bits');
legend('Q(sqrt(2 R E_b/N_0))', 'simulated'); title(['Channel-model check, code = ' code]);

figure; spy(H); title('Parity-check matrix H'); xlabel('variable nodes'); ylabel('check nodes');
figure; subplot(1,2,1); histogram(full(sum(H,1))); title('VN degree'); 
        subplot(1,2,2); histogram(full(sum(H,2))); title('CN degree');