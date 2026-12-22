"""The golden module `logging`: the level `init` and `init_with_level` take from the environment variable and from their default (D14,
ADR 003). Class A. Levels are Rust's numbers: 0 off, 1 error, 2 warn, 3 info, 4 debug, 5 trace."""
import itertools

import golden as G
from emit import logfilter as L

WORDS = ["trace", "debug", "info", "warn", "error", "off", "TRACE", "Debug", "iNFO", "0", "1", "2", "3", "4", "5", "05", "0000000000000000000005"]
REFUSED = ["6", "10", "15", "51", "brahmanda=12", "-1", "-0", "1.0", "99999999999999999999999", "+3", "+", " ", "\t", " debug", "debug ", "de bug", "debugg",
           "deb", "warning", "none", "all", "fatal", "Brahmanda", "brahmand", "brahmandas", "brahmanda::halo", "brahmanda::halo=debug", "brahmanda::cosmology=off,brahmanda=debug",
           "brahmandas=debug", "other=debug", "debug,other=off", "brahmanda =debug", "brahmanda= debug", "brahmanda=debug ", "brahmanda==debug", "brahmanda=debug=info", "brahmanda=6",
           "brahmanda=+", "brahmanda=-1", "brahmanda=verbose", "=debug", "=", "brahmanda:debug", "brahmanda[span]=debug", "[span]=debug", "brahmanda{x}=debug", "debug;info",
           "debug info", "brahmandb", "brahmandb=debug", "brahmandaa", "d\u00e9bug", "ब्रह्माण्ड=debug", "debug,verbose", "verbose,debug", "\x00", "brahmanda=debug,brahmanda::morphology=off"]
DEFAULTS = ["info", "debug", "trace", "warn", "off", "", ",", "verbose", "verbose,debug", "brahmanda=debug", "brahmanda=debug,trace", "info,brahmanda", "6", "INFO", "4", "brahmanda=9,warn",
            "brahmanda=debug,brahmanda=9", "warn,9", "9,warn,brahmanda=off,brahmanda=x"]


def emit():
    L.self_checks()
    m = G.Module("logging")
    items = WORDS + ["brahmanda", "brahmanda="] + ["brahmanda=" + w for w in WORDS] + ["brahmanda=+3", "brahmanda=+5"]
    few = ["", "debug", "error", "off", "brahmanda", "brahmanda=warn", "brahmanda=OFF", "brahmanda=+3"]
    values = ["", ",", ",,"] + items + [a + "," + b for a, b in itertools.product(few, few)] + [f"info,{a},{b}," for a, b in itertools.product(few, few)]
    for text in dict.fromkeys(values):
        if L.level(text) is None:
            raise ValueError(f"{text!r} should be read")
    for text in REFUSED:
        if L.level(text) is not None:
            raise ValueError(f"{text!r} should be refused")
    m.row("logging::init", "A", [G.NONE], [G.i(3)], "unset")
    for text in dict.fromkeys(values + REFUSED):
        lv = L.level(text)
        m.row("logging::init", "A", [G.s(text)], [G.i(3 if lv is None else lv)], "refused: the default" if lv is None else "")
    for default in dict.fromkeys(DEFAULTS + values + REFUSED):
        m.row("logging::init_with_level", "A", [G.s(default), G.NONE], [G.i(L.lenient(default))], "unset")
    for default, text in itertools.product(DEFAULTS, ["", "debug", "brahmanda=warn", "other=debug", "6"]):
        lv = L.level(text)
        m.row("logging::init_with_level", "A", [G.s(default), G.s(text)], [G.i(L.lenient(default) if lv is None else lv)], "refused" if lv is None else "")
    return m
