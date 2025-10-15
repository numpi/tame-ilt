function result = isfloatorvpa(x)
if isfloat(x)
    result = true;
elseif isa(x, 'sym')
    if all(isSymType(x, 'integer') + isSymType(x, 'vpareal') + isSymType(x, 'complex'))
        result = true;
    else
        result = false;
    end
else
    result = false;
end

           