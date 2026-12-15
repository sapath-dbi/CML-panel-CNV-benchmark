PRINT_WIDTH = 5.77
POINTS = dict(letter=11, title=9, axis=8.5, label=8, small=7, tiny=6)


def sizes(width, printed=PRINT_WIDTH):
    return {k: v * width / printed for k, v in POINTS.items()}
