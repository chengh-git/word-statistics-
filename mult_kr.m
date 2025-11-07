function result = mult_kr(varargin)
    
    result = 1;
    
    
    for i = 1:nargin
        matrix = varargin{i};
        
        result = kron(result, matrix);
    end
end

