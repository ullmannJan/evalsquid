def table_start(scheme:str, headings:str, FloatBarrier:bool=False):
    """
    Create Header of Latex table

    :param str scheme: styling of table elements e.g. |c|c|c|
    :param str headings: headings line
    :return: beginning of latex table code
    :rtype: str 
    """
    output = fr"""\begin{{table}}[h!]
\begin{{center}}
\begin{{tabular}}{{{scheme}}}
\hline
{headings} \\
\hline
"""
    if FloatBarrier:
        return r"\FloatBarrier" + output
    else:
        return output
def table_end(caption:str, label:str, FloatBarrier:bool=False):
    """
    Create end of latex table

    :param str caption: caption belonging to table
    :param str label: label to reference table
    :return: end of table in latex code
    :rtype: str
    """
    output = fr"""\end{{tabular}}
\caption{{\label{{tab:{label}}} {caption}}}
\end{{center}}
\end{{table}}
"""
    if FloatBarrier:
        output += r"\FloatBarrier"
    return output

def gen_table(scheme:str, headings:str, content:str, caption:str, label:str, FloatBarrier=False):
    """
    Full Latex code generation for table.

    :param str scheme: styling of table elements e.g. |c|c|c|
    :param str headings: headings line
    :param str caption: caption belonging to table
    :param str label: label to reference table
    :return: table in latex code
    :rtype: str
    """
    return table_start(scheme, headings, FloatBarrier=FloatBarrier) + content + table_end(caption, label, FloatBarrier=FloatBarrier)

def array_to_row(array, and_at_end=False, double_backslash=True, hline=False, wrap_element=("", "")):
    """
    Conversion of list/array to latex table row.

    :param list/array array: array
    :param bool and_at_end: option to add & at the end of the row
    :param bool breakline: option to add \\ at end of row
    :param bool hline: option to add hline after row
    :return: table row in latex code
    :rtype: str
    """
    output = ""
    for i in array:
        output += f" {wrap_element[0]}{i}{wrap_element[1]} &"
    if not and_at_end:
        output = output[:-1] 
        if double_backslash:  output += r"\\" 
        if hline: output += "\n\\hline"
    return output
    