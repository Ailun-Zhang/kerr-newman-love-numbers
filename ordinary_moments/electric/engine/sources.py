"""Test both field equation residuals in the exact ring."""
def no(field):
    return not any(a for row in field[0] for a in row) and not any(field[1])
