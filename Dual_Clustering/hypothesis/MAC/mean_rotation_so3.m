% Karcher mean implementation (simple iterative)
function Rmean = mean_rotation_so3(Rs)
    % Rs: 3x3xM
    M = size(Rs,3);
    Rmean = Rs(:,:,1);
    for iter=1:50
        vecs = zeros(M,3);
        for i=1:M
            Rrel = Rs(:,:,i) * Rmean';
            rvec = rotm2axang(Rrel); % MATLAB: returns [axis, angle], you might implement log map
            % convert axang to rotvec:
            axis = rvec(1:3); angle = rvec(4);
            vecs(i,:) = axis * angle;
        end
        mean_vec = mean(vecs,1);
        if norm(mean_vec) < 1e-8, break; end
        dR = axang2rotm([mean_vec/norm(mean_vec), norm(mean_vec)]);
        Rmean = dR * Rmean;
    end
end