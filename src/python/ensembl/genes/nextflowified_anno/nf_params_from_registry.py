import argparse
import json
import os

from ensembl.genes.info_from_registry.start_pipeline_from_registry \
    import get_metadata_from_registry

from ensembl.genes.info_from_registry.taxonomy_helper import (
    assign_clade
)
from ensembl.genes.metrics.busco_lineage_selector import get_dataset_match

from datetime import date, datetime



def get_taxonomy_info_from_registry(  # pylint:disable=too-many-locals
    server_info: dict,  # pylint:disable=redefined-outer-name
    assembly_accession: str,
    settings: dict,
) -> dict:
    """
    Enrich registry metadata with clade assignments and derived pipeline variables.

    Args:
        server_info (dict): Server connection details.
        assembly_accession (str): Genome assembly accession.
        settings (dict): Pipeline settings.

    Returns:
        dict: Enriched metadata dictionary with added fields for pipeline usage.
    """

    registry_info = get_metadata_from_registry(
        server_info, assembly_accession, settings
    )

    if registry_info is None:
        raise RuntimeError(f"No registry metadata found for {assembly_accession}")
    clade, genus_id, clade_metadata = assign_clade(server_info, registry_info)

    registry_info["clade"] = clade
    registry_info["genus_taxon_id"] = genus_id

    if clade_metadata:
        registry_info.update(clade_metadata)

    return registry_info

def assemble_busco_and_qc_params(info_dict):
    # Assign BUSCO lineage
    busco_lineage_file = os.path.join(
        str(os.environ.get("ENSCODE")),
        "ensembl-genes",
        "src",
        "python",
        "ensembl",
        "genes",
        "metrics",
        "busco_lineage.json",
    )

    with open(
        busco_lineage_file, "r"
    ) as f:  # pylint:disable=unspecified-encoding
        dataset = json.load(f)

    ncbi_url = f"https://api.ncbi.nlm.nih.gov/datasets/v2alpha/taxonomy/taxon/{info_dict['taxon_id']}/dataset_report"

    busco_group_find = get_dataset_match(ncbi_url, dataset)

    if busco_group_find is not None:
        print(
            f"Closest BUSCO lineage identified as {busco_group_find} for taxon ID {info_dict['taxon_id']}"
        )
        info_dict["busco_group"] = busco_group_find
    else:
        print(
            f"Falling back on BUSCO lineage from clade settings {info_dict['busco_group']}"
        )
    
    return info_dict

def json_serial(obj):
    """
    JSON serializer for objects not serializable by default json code

    This might be a bit unnecessary, I'm not sure if we actually use the date information we save 
    (which is what we need the serialiser for)
    """

    if isinstance(obj, (datetime, date)):
        return obj.isoformat()
    raise TypeError ("Type %s not serializable" % type(obj))


def make_json_of_params_for_nf_pipeline(registry_info, output_json):
    with open(output_json, 'w', encoding='utf-8') as f:
        json.dump(registry_info, f, indent=4, default=json_serial)

def parse_args():
    parser = argparse.ArgumentParser(description="Arguments for script to convert paftools bedfiles to gtfs")
    parser.add_argument("--db_host", required=True, help="Host for registry database")
    parser.add_argument("--db_user", required=True, help="username to connect to registry database")
    parser.add_argument("--db_port", required=True, help="Port to connect to registry database")
    parser.add_argument("--db_name", required=True, help="Name of registry db")
    parser.add_argument("--gca", required=True, help="GCA accession")
    parser.add_argument("--output_json", required=True, help="Path to json to dump nextflow params to")
    args = parser.parse_args()
    return args



if __name__ == "__main__":
    args = parse_args()
    server_info = {
        'registry': {
            'db_host': args.db_host,
            'db_user': args.db_user,
            'db_port': args.db_port,
            'db_name': args.db_name
        }
    }

    settings = {}
    print('get taxonomy info')
    registry_info = get_taxonomy_info_from_registry(server_info, args.gca, settings)
    print(registry_info)
    print('run assemble_busco')
    registry_info = assemble_busco_and_qc_params(registry_info)
    print('write json')
    make_json_of_params_for_nf_pipeline(registry_info, args.output_json)
    print(registry_info)


    # Possible TODO - check if already annotated
    # We do this check in ensembl-anno currently but I'm not sure what we change based on it
