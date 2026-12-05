"""Exercise the decimal block obstruction at small sizes. Python 3, no dependencies."""
def check(base, width, degree, exponent):
    block = 10**width
    scale = block**(degree*exponent)
    value = base**exponent
    assert scale <= value < 10*scale
    if exponent < 10:
        assert value % block**2 == 1 + exponent*block
        forced_prefix = (block + exponent)*block//10
        actual_prefix = value // (scale*10//block**2)
    else:
        assert value % block == 1
        forced_prefix = block//10
        actual_prefix = value // (scale*10//block)
    assert actual_prefix > forced_prefix
    decimal = str(value)
    assert decimal != decimal[::-1]

cases = 0
for width in (1, 2):
    block = 10**width
    # degree one (both pairs overlap), and degree four with one unrestricted block
    for base, degree in [(block+1, 1)] + [
        (block**4 + block**3 + middle*block**2 + block + 1, 4)
        for middle in range(block)
    ]:
        for exponent in range(5, 2*block+1):
            if (block+2)**exponent <= 10*block**exponent:
                check(base, width, degree, exponent)
                cases += 1
print(f"Checked {cases} positive-family examples.")
negative_cases = 0
for width in (1, 2):
    block = 10**width
    for exponent in range(3, 3*block, 2):
        value = (block-1)**exponent
        if 10*value < block**exponent:
            continue
        decimal = str(value)
        assert len(decimal) == width*exponent
        assert decimal.endswith("9"*width)
        assert not decimal.startswith("9"*width)
        negative_cases += 1
print(f"Checked {negative_cases} negative-family examples.")
