import base64
import json
import os
import re
import sys
import time
from typing import Dict, List, Optional

import requests
from requests.adapters import HTTPAdapter
from urllib3.util import Retry


API_BASE = "https://open-reaction-database.org/api"
USER_AGENT = (
    "Mozilla/5.0 (Windows NT 10.0; Win64; x64) "
    "AppleWebKit/537.36 (KHTML, like Gecko) "
    "Chrome/120.0.0.0 Safari/537.36 ORD-Scraper/2.0"
)

# Core component categories
CORE_KEYS = {"base", "solvent", "amine", "aryl halide", "metal", "ligand"}
EXTRA_WHITELIST = {"carboxylic acid", "additive", "activation agent"}


def make_session() -> requests.Session:
    """Create a requests session with retry logic."""
    session = requests.Session()
    retries = Retry(
        total=5,
        connect=5,
        read=5,
        backoff_factor=0.8,
        status_forcelist=[429, 500, 502, 503, 504],
        allowed_methods=["GET", "POST"],
        raise_on_status=False,
    )
    adapter = HTTPAdapter(max_retries=retries)
    session.mount("http://", adapter)
    session.mount("https://", adapter)
    session.headers.update({
        "User-Agent": USER_AGENT,
        "Accept": "application/json, text/plain, */*",
    })
    return session


def submit_query(session: requests.Session, dataset_id: str, limit: int = 100) -> str:
    """Submit a query to fetch reactions from a dataset."""
    url = f"{API_BASE}/submit_query"
    params = {"dataset_id": dataset_id, "limit": limit}
    resp = session.get(url, params=params, timeout=30)
    resp.raise_for_status()
    task_id = resp.text.strip().strip('"')
    return task_id


def fetch_query_result(session: requests.Session, task_id: str, poll_timeout_s: int = 60) -> List[Dict]:
    """Poll for query results until ready or timeout."""
    url = f"{API_BASE}/fetch_query_result"
    params = {"task_id": task_id}
    start = time.time()
    
    while True:
        resp = session.get(url, params=params, timeout=30)
        if resp.status_code == 200:
            try:
                return resp.json()
            except json.JSONDecodeError:
                return []
        elif resp.status_code in (202, 400):
            if time.time() - start > poll_timeout_s:
                raise TimeoutError(
                    f"Query result not ready for task_id={task_id} within {poll_timeout_s}s "
                    f"(status={resp.status_code})."
                )
            time.sleep(1.0)
            continue
        else:
            resp.raise_for_status()


def decode_reaction_proto(proto_b64: str):
    """Decode base64-encoded protobuf reaction data."""
    try:
        from ord_schema.proto import reaction_pb2
    except ImportError as e:
        print("ERROR: ord_schema is not installed or incompatible.", file=sys.stderr)
        print("This is likely due to Python 3.14 compatibility issues.", file=sys.stderr)
        print("Solution: Use Python 3.11 or 3.12", file=sys.stderr)
        print("  1. Install Python 3.12 from python.org", file=sys.stderr)
        print("  2. Create venv: py -3.12 -m venv venv312", file=sys.stderr)
        print("  3. Activate: venv312\\Scripts\\activate", file=sys.stderr)
        print("  4. Install: pip install ord-schema requests", file=sys.stderr)
        raise
    
    raw = base64.b64decode(proto_b64)
    rxn = reaction_pb2.Reaction()
    rxn.ParseFromString(raw)
    return rxn


def compound_identifiers_to_text(identifiers) -> str:
    """Extract and join all identifier values from a compound."""
    texts: List[str] = []
    for ident in identifiers:
        try:
            val = ident.value
            if val:
                texts.append(val)
        except Exception:
            continue
    
    # Remove duplicates while preserving order
    seen = set()
    out = []
    for x in texts:
        if x not in seen:
            out.append(x)
            seen.add(x)
    
    return "; ".join(out)


def normalize_key(k: str) -> str:
    """Normalize component key for classification."""
    k = k.strip().lower().replace("_", " ")
    k = k.replace("aryl halides", "aryl halide").replace("arylhalide", "aryl halide")
    return k


def classify_target(norm: str) -> Optional[str]:
    """Classify a normalized key into a component category."""
    if "base" in norm:
        return "base"
    if "solvent" in norm:
        return "solvent"
    if "amine" in norm:
        return "amine"
    if "aryl" in norm and ("halide" in norm or "bromide" in norm or "chloride" in norm or "iodide" in norm):
        return "aryl halide"
    if "metal" in norm or "catalyst" in norm:
        return "metal"
    if "ligand" in norm:
        return "ligand"
    if norm in EXTRA_WHITELIST:
        return norm
    # Match patterns like m1, m2, m1_m2, etc.
    if re.fullmatch(r"m\d(?:_m\d)*", norm):
        return norm
    return None


def map_role_enum(role_enum) -> Optional[str]:
    """Map reaction role enum to string name."""
    try:
        from ord_schema.proto import reaction_pb2
        try:
            return reaction_pb2.ReactionRole.Name(role_enum)
        except Exception:
            pass
    except Exception:
        pass
    
    # Fallback mapping for common roles
    try:
        numeric = int(role_enum)
    except Exception:
        numeric = None
    
    if numeric is not None:
        return {
            1: "REACTANT",
            2: "REAGENT",
            3: "SOLVENT",
            4: "CATALYST"
        }.get(numeric, str(numeric))
    
    return str(role_enum)


def extract_roles(rxn) -> Dict[str, Dict]:
    """Extract all reaction components and their roles from a reaction object."""
    # Initialize core component categories
    roles_raw: Dict[str, List[Dict]] = {k: [] for k in CORE_KEYS}
    
    try:
        inputs_map = rxn.inputs
    except Exception:
        inputs_map = {}
    
    # Process each input component
    for key in inputs_map:
        norm = normalize_key(key)
        target = classify_target(norm)
        if not target:
            continue
        
        is_core = target in CORE_KEYS
        
        try:
            reaction_input = inputs_map[key]
            for comp in reaction_input.components:
                # Extract compound identifier text
                text = compound_identifiers_to_text(comp.identifiers)
                
                # Extract reaction role
                try:
                    role_name = map_role_enum(comp.reaction_role)
                except Exception:
                    role_name = None
                
                # Store in appropriate category
                if text:
                    comp_data = {
                        "value": text,
                        "reaction_role": role_name
                    }
                    
                    if is_core:
                        roles_raw[target].append(comp_data)
                    else:
                        roles_raw.setdefault(target, []).append(comp_data)
        
        except Exception as e:
            print(f"Warning: Error processing component '{key}': {e}", file=sys.stderr)
            continue
    
    return {"raw": roles_raw}


def scrape_ord_browse(
    max_datasets: Optional[int] = None,
    per_dataset_limit: int = 0,
    dataset_ids: Optional[List[str]] = None,
    reactants_only: bool = False
) -> List[Dict]:
    """
    Scrape ORD API and extract reaction component data.
    
    Args:
        max_datasets: Maximum number of datasets to process
        per_dataset_limit: Number of reactions per dataset (0 = all)
        dataset_ids: Specific dataset IDs to process
        reactants_only: Filter to only include REACTANT components
    
    Returns:
        List of reaction data dictionaries
    """
    session = make_session()
    
    # Fetch available datasets
    print("Fetching dataset list from ORD API...", file=sys.stderr)
    datasets_resp = session.get(f"{API_BASE}/datasets", timeout=30)
    datasets_resp.raise_for_status()
    datasets = datasets_resp.json()
    print(f"Found {len(datasets)} total datasets", file=sys.stderr)
    
    results: List[Dict] = []
    count = 0
    dsid_set = set(dataset_ids or [])
    
    # Process each dataset
    for ds in datasets:
        dataset_id = ds.get("dataset_id")
        name = ds.get("name", "Unnamed")
        description = ds.get("description", "")
        num_rxns = ds.get("num_reactions", 0)
        
        # Filter by dataset ID if specified
        if dsid_set and dataset_id not in dsid_set:
            continue
        
        count += 1
        if max_datasets and count > max_datasets:
            break
        
        print(f"\n[{count}] Processing: {dataset_id}", file=sys.stderr)
        print(f"    Name: {name}", file=sys.stderr)
        print(f"    Reactions: {num_rxns}", file=sys.stderr)
        
        try:
            # Determine limit
            effective_limit = per_dataset_limit if per_dataset_limit > 0 else num_rxns
            
            # Submit query
            task_id = submit_query(session, dataset_id, limit=effective_limit)
            print(f"    Task ID: {task_id}", file=sys.stderr)
            
            # Fetch results
            items = fetch_query_result(session, task_id, poll_timeout_s=60)
            print(f"    Retrieved {len(items)} reactions", file=sys.stderr)
            
            # Process each reaction
            for idx, item in enumerate(items, 1):
                reaction_id = item.get("reaction_id")
                proto_b64 = item.get("proto")
                
                if not proto_b64:
                    print(f"    Warning: Reaction {idx} has no proto data", file=sys.stderr)
                    continue
                
                try:
                    # Decode protobuf data
                    rxn = decode_reaction_proto(proto_b64)
                    roles = extract_roles(rxn)
                    
                    # Build result
                    result = {
                        "dataset_id": dataset_id,
                        "raw": roles.get("raw", {})
                    }
                    
                    # Filter to reactants only if requested
                    if reactants_only:
                        new_raw = {}
                        for k, arr in result["raw"].items():
                            new_raw[k] = [
                                x for x in arr 
                                if str(x.get("reaction_role")) == "REACTANT"
                            ]
                        result["raw"] = new_raw
                    
                    results.append(result)
                
                except Exception as e:
                    print(f"    Error decoding reaction {idx}: {e}", file=sys.stderr)
                    results.append({
                        "dataset_id": dataset_id,
                        "raw": {k: [] for k in CORE_KEYS},
                        "error": f"decode_failed: {e}"
                    })
        
        except Exception as e:
            print(f"    Error processing dataset: {e}", file=sys.stderr)
            results.append({
                "dataset_id": dataset_id,
                "raw": {k: [] for k in CORE_KEYS},
                "error": str(e)
            })
        
        # Rate limiting
        time.sleep(0.1)
    
    return results


def write_json(rows: List[Dict], json_path: str) -> None:
    """Write results to JSON file."""
    with open(json_path, "w", encoding="utf-8") as f:
        json.dump(rows, f, ensure_ascii=False, indent=2)
    print(f"\nOutput written to: {json_path}", file=sys.stderr)


def main():
    import argparse
    
    parser = argparse.ArgumentParser(
        description="Scrape Open Reaction Database and extract reaction component roles.",
        formatter_class=argparse.RawDescriptionHelpFormatter,
        epilog="""
Examples:
  # Scrape 2 datasets with 5 reactions each
  python ord_scraper.py --max_datasets 2 --per_dataset_limit 5
  
  # Scrape specific dataset
  python ord_scraper.py --dataset_ids ord_dataset-00000001
  
  # Scrape all datasets (WARNING: This will take hours!)
  python ord_scraper.py --all
  
  # Get only reactant components
  python ord_scraper.py --max_datasets 1 --reactants_only
        """
    )
    
    parser.add_argument(
        "--all",
        action="store_true",
        help="Scrape all datasets (ignores max_datasets and per_dataset_limit)"
    )
    parser.add_argument(
        "--max_datasets",
        type=int,
        default=2,
        help="Maximum number of datasets to scrape (default: 2)"
    )
    parser.add_argument(
        "--per_dataset_limit",
        type=int,
        default=5,
        help="Number of reactions per dataset (default: 5, 0 = all)"
    )
    parser.add_argument(
        "--json_out",
        default=os.path.join(os.getcwd(), "ord_browse.json"),
        help="Output JSON file path (default: ord_browse.json)"
    )
    parser.add_argument(
        "--dataset_ids",
        type=str,
        default=None,
        help="Comma-separated dataset IDs to scrape (e.g., 'ord_dataset-00000001,ord_dataset-00000002')"
    )
    parser.add_argument(
        "--reactants_only",
        action="store_true",
        help="Filter to only include components with REACTANT role"
    )
    parser.add_argument(
        "targets",
        nargs="*",
        default=[],
        help="Dataset IDs or URLs containing dataset IDs"
    )
    
    args = parser.parse_args()
    
    # Parse dataset IDs from various sources
    ds_ids: Optional[List[str]] = None
    if args.dataset_ids:
        ds_ids = [x.strip() for x in args.dataset_ids.split(",") if x.strip()]
    
    # Extract dataset IDs from target arguments
    extracted_ids: List[str] = []
    for t in args.targets:
        m = re.search(r"ord_dataset-[0-9a-f]+", t)
        if m:
            extracted_ids.append(m.group(0))
        elif t.startswith("ord_dataset-"):
            extracted_ids.append(t)
    
    if extracted_ids:
        ds_ids = extracted_ids
    
    # Handle --all flag
    if args.all:
        args.max_datasets = None
        args.per_dataset_limit = 0
        print("\n" + "="*60, file=sys.stderr)
        print("WARNING: Scraping ALL datasets will take many hours!", file=sys.stderr)
        print("="*60 + "\n", file=sys.stderr)
    
    # Print configuration
    print("\n" + "="*60, file=sys.stderr)
    print("ORD Scraper Configuration", file=sys.stderr)
    print("="*60, file=sys.stderr)
    print(f"Max datasets: {args.max_datasets or 'ALL'}", file=sys.stderr)
    print(f"Reactions per dataset: {args.per_dataset_limit or 'ALL'}", file=sys.stderr)
    print(f"Specific dataset IDs: {ds_ids or 'None'}", file=sys.stderr)
    print(f"Reactants only: {args.reactants_only}", file=sys.stderr)
    print(f"Output file: {args.json_out}", file=sys.stderr)
    print("="*60 + "\n", file=sys.stderr)
    
    try:
        # Scrape data
        rows = scrape_ord_browse(
            max_datasets=args.max_datasets,
            per_dataset_limit=args.per_dataset_limit,
            dataset_ids=ds_ids,
            reactants_only=args.reactants_only
        )
        
        # Write output
        write_json(rows, args.json_out)
        
        # Print summary
        print("\n" + "="*60, file=sys.stderr)
        print(f"✓ Successfully scraped {len(rows)} reactions", file=sys.stderr)
        print(f"✓ Output saved to: {args.json_out}", file=sys.stderr)
        print("="*60 + "\n", file=sys.stderr)
        
    except Exception as e:
        print(f"\n✗ Scrape failed: {e}", file=sys.stderr)
        import traceback
        traceback.print_exc()
        sys.exit(1)


if __name__ == "__main__":
    main()