"""
Module that contains lots of useful functions for strings

"""

def print_unit(unit, add_tex=True, add_brackets=True, add_gap=False):
    """
    outputs unit in siunitx form
    
    Parameters
    ----------
    unit: str
        siunitx string for unit. e.g. "\milli\ampere"
    add_tex: bool
        whether to put the whole thing in $$
    add_brackets: bool
        whether to put the whole thing in sqare brackets
    add_gap: bool
        whether to add distance in front of unit
    """
    output = rf'\si{{{unit}}}' 
    if add_brackets:
        output = r'\left(' + output + r'\right)'
    if add_gap:
        if add_tex:
            output = r'\,' + output
        else:
            output = r' ' + output
    if add_tex:
        output = r'$'+ output + r'$'
    return output


def print_value_unit(value, unit=None, add_tex=True, round_digits=None):
    """
    outputs unit in siunitx form
    
    Parameters
    ----------
    no: float
        number to be printed
    unit: str
        siunitx string for unit. e.g. "\milli\ampere"
    add_tex: bool
        whether to put the whole thing in $$
    round: None/int
        round to this number of decimal places
    """
    if round_digits is not None:
        # value = round(value, round_digits)
        value = f"{value:.{round_digits}f}"
    if unit is None:
        output = rf'\num{{{value}}}' 
    else:
        output = rf'\SI{{{value}}}{{{unit}}}' 

    if add_tex:
        output = '$'+ output + '$'
    return output

def num_2_si_factor(unit_factor):
    """
    convert numbers in SI names. E.g. 10e-3 --> '\milli'
    
    Parameters:
    -----------
    unit_factor: double
        number to be translated
    """
    
    match unit_factor:
        case 1e-12:
            return r'\pico'
        case 1e-9:
            return r'\nano'
        case 1e-6:
            return r'\micro'
        case 1e-3:
            return r'\milli'
        case 1e-2:
            return r"\centi"
        case 1e-1:
            return r"\deci"
        case 1:
            return ""
        case 1e3:
            return r'\kilo'
        case 1e6:
            return r'\mega'
        case 1e9:
            return r'\giga'
        case 1e12:
            return r'\tera'
        case _:    
            raise ValueError("The given value can not be expressed in terms of 10^(3n)")


def tex_(main_word, sub=None, upright=True, add_tex=True):
    """
    easy way to create a subindex or sub word in a string for latex that is upright
    
    Parameters:
    -----------
    main_word: str
        main word that is being attached to
    sub: None/str
        sub string
    upright: bool
        whether sub string is upright or not
    add_tex: bool
        whether to add $ at beginning and end of string
    """
    
    output = main_word
    if sub is not None:
        if upright:
            sub = r"\mathrm{" + sub + r"}"

        output += r"_{" + sub + r"}" 

    if add_tex:
        output = r'$'+ output + r'$'
    return output

def print_name_value_unit(name="", sub=None, 
                          value=None, 
                          unit=None, 
                          round_digits=None,
                          add_tex=True, upright=True,
                          add_brackets=True):
    """
    print variable with name, value and unit. 
    without value, unit will be displayed in []
    without value and without unit, same behavior as strings.tex_

    Parameters:
    -----------
    name: str
        name of variable
    sub: None/str
        sub of variable
    value: None/num
        value of variable
    unit: None/str
        unit of variable as in siunitx
    add_tex: bool
        add $ at beginning and end
    upright: bool
        sub is upright or not
    """

    output = tex_(name, sub=sub, add_tex=False, upright=upright) 
    if value is not None:
        output += " = " + print_value_unit(value, unit, 
                                           add_tex=False, 
                                           round_digits=round_digits)
    elif unit is not None:
        output += print_unit(unit, add_tex=False, add_gap=True, add_brackets=add_brackets)
    if add_tex:
        output = r'$'+ output + r'$'
    return output
pnvu = print_name_value_unit

def tex_boxed(input, remove_tex=True, add_tex=False):
    """
    string is surrounded by \boxed{...}
    
    Parameters:
    input: str
        string inside \boxed{...}
    remove_tex: bool
        if string already has $$ remove them first.
    add_tex: bool
        add $ to beginning and end.
    """
    if remove_tex:
        input = input[1:-1]
    output = r"\boxed{" + input + r"}"
    if add_tex:
        output = r'$'+ output + r'$'
    return output