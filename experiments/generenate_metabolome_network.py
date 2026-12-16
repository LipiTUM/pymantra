import pickle
from pathlib import Path

import matplotlib.pyplot as plt
import networkx as nx
import pandas as pd
from utils import init_logger, parse_to_graphml

from pymantra.database import APINetworkGenerator, NetworkGenerator, get_auth_from_env
from pymantra.plotting import plot_directed_graph, plot_undirected_graph

logger = init_logger("metabolome_network_generator")

if __name__ == "__main__":
    from argparse import ArgumentParser

    parser = ArgumentParser()
    parser.add_argument(
        "--api-url",
        default="",
        help=(
            "Path to the mantra API. Overrides .env settings "
            "and allows to use a local database or the public API"
        ),
    )
    args = parser.parse_args()

    env_file = Path(__file__).parent.parent / ".env"
    if env_file.exists():
        AUTH = get_auth_from_env(env_file)

        try:
            generator = NetworkGenerator("bolt://127.0.0.1:7687", AUTH)
        except ConnectionError:
            logger.warning(
                "Connection to local database failed. Defaulting to online.",
                "If you want to use a local database, adapt the URI and/or .env file",
            )
            generator = APINetworkGenerator()
    elif args.api_url:
        generator = APINetworkGenerator(args.api_url)
    else:
        generator = APINetworkGenerator()

    base_path = Path(__file__).parent.absolute() / "Metabolome"
    data = pd.read_csv(base_path / "metabolite_data.csv", index_col=0)

    metabolites = set(data.index)
    edges = generator.get_reaction_subgraph(set(), set(), metabolites)
    graph = generator.as_networkx(edges=edges, reaction_subgraph=True)

    pickle.dump(graph, open(base_path / "mantra_graph.pickle", "wb"))

    # dictionaries are not handled in graphml => removing
    parse_to_graphml(graph)
    nx.write_graphml(graph, base_path / "mantra_graph.graphml")

    # plotting
    fig, ax = plt.subplots(figsize=(16, 9))
    plot_directed_graph(graph, ax=ax, font_size=5)
    plt.tight_layout()
    fig.savefig(base_path / "mantra_graph_directed.pdf")
    plt.close(fig)

    fig, ax = plt.subplots(figsize=(16, 9))
    plot_undirected_graph(graph, ax=ax, font_size=5)
    plt.tight_layout()
    fig.savefig(base_path / "mantra_graph.pdf")
    plt.close(fig)
