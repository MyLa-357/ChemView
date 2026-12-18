"""Gaussian route and input-card requirements shared by structure exporters."""

import re


def gaussian_route_tokens(route):
    route = re.sub(r"^\s*#(?:[pnt](?=\s|$))?", "", route, flags=re.I)
    route = re.sub(r"\s*([=/,])\s*", r"\1", route.strip())
    tokens = []
    first = depth = 0
    for index, char in enumerate(route):
        if char.isspace() and depth == 0:
            if first < index:
                tokens.append(route[first:index])
            first = index + 1
        depth += (char == "(") - (char == ")")
    if first < len(route):
        tokens.append(route[first:])
    return tokens


def gaussian_card_requirements(route):
    tokens = [token.lower() for token in gaussian_route_tokens(route)]
    basis = ecp = other = False
    for token in tokens:
        key = re.split(r"[=(]", token, 1)[0]
        basis |= bool(re.search(r"(?:^|/)gen(?:ecp)?(?:$|/)", token))
        ecp |= bool(re.search(r"(?:^|/)genecp(?:$|/)", token)) or (
            key == "pseudo" and (token == "pseudo" or bool(re.search(r"\b(?:read|cards|old)\b", token))))
        other |= (key == "geom" and "connectivity" in token) or key in {
            "extrabasis", "extradensitybasis", "modredundant", "genbs", "readisotopes",
        } or (key != "pseudo" and bool(re.search(r"\b(?:read|cards|readisotopes)\b", token)))
    return basis, ecp, other
