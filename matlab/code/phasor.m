function [ out ] = phasor( in )


if isstruct(in)
    if length(in) > 1
        for ii = 1:length(in)
            out(ii) = phasor(in(ii));
        end
        return
    end
    fn = fieldnames(in);
    out = struct;
    for ii = 1:length(fn)
        if isreal(getfield(in,fn{ii}));
            out = setfield(out,fn{ii},getfield(in,fn{ii}));
        else
            out= setfield(out,fn{ii},phasor(getfield(in,fn{ii})));
        end
    end
    return
end

if iscell(in)
    out = cell(size(in));
    for ii = 1:prod(size(in))
        out{ii} = phasor(in{ii});
    end
    return
end

if ischar(in)
   out = in;
   return;
end

[N,M] = size(in);
out = zeros(N,2*M);
for ii = 1:M
    out(:,2*(ii-1)+1) = abs(in(:,ii));
    out(:,2*ii) = atan2(imag(in(:,ii)),real(in(:,ii))) * 180 / pi;
end

return

