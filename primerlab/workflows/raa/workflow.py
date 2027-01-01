from typing import Dict, Any
import os
from datetime import datetime, timezone
from primerlab.core.models import WorkflowResult, Amplicon, RunMetadata
from primerlab.core.tools.primer3_wrapper import Primer3Wrapper
from primerlab.core.sequence import SequenceLoader
from primerlab.core.logger import get_logger
from primerlab.core.exceptions import WorkflowError
from primerlab.workflows.raa.qc import RAAQC
from primerlab.workflows.raa.probe import parse_primer3_output, find_exo_probe, annotate_probe, create_amplicon_map

logger = get_logger()

def run_raa_workflow(config: Dict[str, Any]) -> WorkflowResult:
    """
    Executes the RAA workflow (Primers + optional Exo-Probe).
    """
    logger.info("Starting RAA Workflow execution...")

    # 1. Parse Input
    input_config = config.get("input", {})
    raw_sequence = input_config.get("sequence")
    seq_path = input_config.get("sequence_path")
    preserve_iupac = input_config.get("preserve_iupac", True)
    input_type = input_config.get("type", "auto")

    try:
        if seq_path:
            sequence = SequenceLoader.load(seq_path, preserve_iupac=preserve_iupac, input_type=input_type)
        elif raw_sequence:
            sequence = SequenceLoader.load(raw_sequence, preserve_iupac=preserve_iupac, input_type=input_type)
        else:
            raise WorkflowError("No sequence provided.", "ERR_WORKFLOW_001")
    except Exception as e:
        raise WorkflowError(f"Sequence loading failed: {e}", "ERR_WORKFLOW_SEQ")

    logger.info(f"Input sequence length: {len(sequence)} bp")

    # 2. Run Primer3
    probe_cfg = config.get("parameters", {}).get("probe", {})
    probe_enabled = probe_cfg.get("enabled", False)

    if not probe_enabled:
        logger.info("RAA Mode: Primer-only (Probe disabled)")
        if "probe" in config.get("parameters", {}):
            # Tell Primer3 not to design internal oligos
            config["parameters"]["probe"]["enabled"] = False
    else:
        logger.info(f"RAA Mode: Probe-based ({probe_cfg.get('type', 'exo')})")
        # Ensure Primer3Wrapper knows to pick internal oligos
        if "probe" not in config["parameters"]:
            config["parameters"]["probe"] = {}
        config["parameters"]["probe"]["enabled"] = True

    # 2. Run Search
    # Default: pass the entire sequence to Primer3 in a single call (no windowing).
    # Windowing is opt-in: only activates when the user explicitly sets
    # 'advanced.window_size' in the config. This avoids silently truncating the
    # search space without the user knowing.
    input_len = len(sequence)
    slice_start = 0

    # Pre-calculate max_workers for auto-balancing (v1.2.3)
    req_cores = config.get("advanced", {}).get("cores")
    if req_cores is None:
        temp_max = min(8, os.cpu_count() or 1)
    else:
        temp_max = int(req_cores)

    windows = []
    slice_start = 0  # Global offset; updated if Smart Slicing is active

    # 2. Run Search
    params = config.get("parameters", {})
    target = params.get("target_region")
    search_strategy = params.get("search_strategy", "standard")
    hard_filter = params.get("hard_qc_filter", False)
    target_quota = params.get("num_candidates", 1000)
    max_iters = params.get("max_search_iterations", 5)

    # Prepare Size Buckets if diversified
    size_ranges = params.get('product_size_range', [[150, 300]])
    if search_strategy == "diversified" and len(size_ranges) == 1:
        s_min, s_max = size_ranges[0]
        step = (s_max - s_min) // 3
        if step >= 20:
            size_ranges = [
                [s_min, s_min + step],
                [s_min + step + 1, s_min + 2 * step],
                [s_min + 2 * step + 1, s_max]
            ]
            logger.info(f"Diversified Search: Splitting range into buckets: {size_ranges}")

    # Windowing Logic (Opt-in)
    user_window_size = config.get("advanced", {}).get("window_size")
    windows = []

    # Smart Slicing is optional. It is bypassed if explicitly disabled in config,
    # or if the input sequence is relatively short (e.g., < 2500 bp) where slicing
    # provides no performance benefit.
    disable_slicing = config.get("advanced", {}).get("disable_smart_slicing", False)
    if input_len < 2500:
        disable_slicing = True

    if target:
        if disable_slicing:
            logger.info("Target detected. Smart Slicing is bypassed (sequence is short or disabled in config). Using full sequence.")
            windows = [(0, len(sequence))]
        else:
            t_start = target.get("start", 0)
            t_len = target.get("length", 150)
            buffer = 300
            slice_start = max(0, t_start - buffer)
            slice_end = min(input_len, t_start + t_len + buffer)
            logger.info(f"Target detected. Slicing: {slice_start}-{slice_end}")
            sequence = sequence[slice_start:slice_end]
            params["target_region"]["start"] = t_start - slice_start

            # Translate excluded_regions to be relative to the sliced sequence
            excluded_regions = params.get("excluded_regions", [])
            translated_excluded = []
            for r in excluded_regions:
                if isinstance(r, dict):
                    r_start = r.get("start", 0)
                    r_len = r.get("length", 0)
                else:
                    r_start, r_len = r[0], r[1]
                overlap_start = max(slice_start, r_start)
                overlap_end = min(slice_end, r_start + r_len)
                if overlap_end > overlap_start:
                    translated_excluded.append({
                        "start": overlap_start - slice_start,
                        "length": overlap_end - overlap_start
                    })
            params["excluded_regions"] = translated_excluded

            windows = [(0, len(sequence))]
    elif user_window_size:
        window_size = int(user_window_size)
        overlap = config.get("advanced", {}).get("overlap", 200)
        for i in range(0, input_len - window_size + 1, window_size - overlap):
            windows.append((i, min(i + window_size, input_len)))
            if windows[-1][1] == input_len: break
    else:
        windows = [(0, input_len)]

    import copy
    p3_wrapper = Primer3Wrapper()
    qc_engine = RAAQC(config)
    
    all_valid_candidates = []
    seen_hashes = set()
    
    # Probe-Centered Search (Probe-First) — only when probe is enabled
    if search_strategy == "probe_centered" and config.get("parameters", {}).get("probe", {}).get("enabled"):
        logger.info("Strategy: Probe-Centered Search. Scanning for optimal probes first...")

        p_cfg = config.get("parameters", {}).get("probe", {})
        p_len = p_cfg.get("size", {}).get("opt", 48)
        probe_pool = []

        for scan_i in range(0, len(sequence) - p_len, 10):
            sub = sequence[scan_i: scan_i + p_len + 100]
            prb = find_exo_probe(sub, 5, 5, config, fwd_start=scan_i)
            if prb and prb.sequence not in [x.sequence for x in probe_pool]:
                probe_pool.append(prb)

        logger.info(f"Found {len(probe_pool)} probe candidates. Finding flanking primers...")
        
        # Min primer size to estimate if probe is too close to sequence boundary
        min_primer_size = params.get("primer_size", {}).get("min", 30)
        min_amplicon = min(s_range[0] for s_range in size_ranges) if size_ranges else 150
        
        for prb in probe_pool[:50]:
            # Skip probes too close to sequence boundaries (no room for flanking primers)
            if prb.start < min_primer_size + 5:
                logger.debug(f"Skipping probe at {prb.start}: too close to sequence start")
                continue
            probe_end = prb.start + prb.length
            if probe_end > len(sequence) - min_primer_size - 5:
                logger.debug(f"Skipping probe at {prb.start}: too close to sequence end ({probe_end}/{len(sequence)})")
                continue
            local_cfg = copy.deepcopy(config)
            # Use SEQUENCE_TARGET so primers are guaranteed to flank the probe
            local_cfg["parameters"]["target_region"] = {"start": prb.start, "length": prb.length}
            try:
                res_dict = p3_wrapper.design_primers(sequence, local_cfg)
                cand_list = parse_primer3_output(res_dict, config)
                for ci, cand in enumerate(cand_list):
                    h = f"{cand['forward'].sequence}_{cand['reverse'].sequence}"
                    if h in seen_hashes:
                        continue
                    # --- STRICT OVERLAP CHECK ---
                    f_end = cand['forward'].start + cand['forward'].length
                    r_start = cand['reverse'].start
                    p_start = prb.start
                    p_end = prb.start + prb.length
                    
                    min_gap = 5 # RAA needs gap for enzyme accessibility
                    if (p_start < f_end + min_gap) or (p_end > r_start - min_gap):
                        logger.debug(f"Overlap detected for probe at {prb.start}. Skipping.")
                        continue

                    # Attach probe to the candidate triplet
                    cand["probe"] = prb

                    # Run QC evaluation
                    qcr = qc_engine.evaluate_pair_extended(cand["forward"], cand["reverse"], cand.get("probe"))

                    seen_hashes.add(h)
                    all_valid_candidates.append({
                        "triplet": cand,
                        "p3_penalty": res_dict.get(f'PRIMER_PAIR_{ci}_PENALTY', 99.0),
                        "product_size": res_dict.get(f'PRIMER_PAIR_{ci}_PRODUCT_SIZE', 0),
                        "qc": qcr
                    })
            except Exception as e:
                logger.warning(f"Probe-centered search failed for probe at {prb.start}: {e}")
                continue



    # STANDARD / DIVERSIFIED SEARCH with Iterative Loop
    else:
        for s_range in size_ranges:
            current_bucket_valid = []
            bucket_quota = target_quota // len(size_ranges)
            excluded_regions = copy.deepcopy(params.get("excluded_regions", []))
            
            for iteration in range(max_iters):
                if len(current_bucket_valid) >= bucket_quota: break
                
                logger.info(f"Search Iteration {iteration+1} for size {s_range} (Found: {len(current_bucket_valid)}/{bucket_quota})")
                
                for start, end in windows:
                    sub_seq = sequence[start:end]
                    local_config = copy.deepcopy(config)
                    local_config["parameters"]["product_size_range"] = [s_range]
                    local_config["parameters"]["num_candidates"] = bucket_quota * 2 # Over-request
                    local_config["parameters"]["excluded_regions"] = excluded_regions
                    
                    try:
                        res_dict = p3_wrapper.design_primers(sub_seq, local_config)
                    except Exception as e:
                        logger.warning(f"Primer3 call failed for size {s_range}: {e}")
                        continue
                    
                    num_returned = res_dict.get('PRIMER_PAIR_NUM_RETURNED', 0)
                        
                    for i in range(num_returned):
                        try:
                            f_seq = res_dict.get(f'PRIMER_LEFT_{i}_SEQUENCE')
                            r_seq = res_dict.get(f'PRIMER_RIGHT_{i}_SEQUENCE')
                            if not f_seq or not r_seq: continue
                            
                            pair_hash = f"{f_seq}_{r_seq}"
                            if pair_hash in seen_hashes:
                                continue
                            
                            # Perform RAPID QC check for dimer threshold
                            # We need to create Primer objects to use QC engine
                            # Minimal dict to trick parse_primer3_output
                            mini_res = {
                                'PRIMER_LEFT_NUM_RETURNED': 1,
                                f'PRIMER_LEFT_0': res_dict.get(f'PRIMER_LEFT_{i}'),
                                f'PRIMER_LEFT_0_SEQUENCE': f_seq,
                                f'PRIMER_LEFT_0_TM': res_dict.get(f'PRIMER_LEFT_{i}_TM'),
                                f'PRIMER_LEFT_0_GC_PERCENT': res_dict.get(f'PRIMER_LEFT_{i}_GC_PERCENT'),
                                f'PRIMER_RIGHT_0': res_dict.get(f'PRIMER_RIGHT_{i}'),
                                f'PRIMER_RIGHT_0_SEQUENCE': r_seq,
                                f'PRIMER_RIGHT_0_TM': res_dict.get(f'PRIMER_RIGHT_{i}_TM'),
                                f'PRIMER_RIGHT_0_GC_PERCENT': res_dict.get(f'PRIMER_RIGHT_{i}_GC_PERCENT'),
                            }
                            if f'PRIMER_INTERNAL_{i}_SEQUENCE' in res_dict:
                                mini_res[f'PRIMER_INTERNAL_0_SEQUENCE'] = res_dict.get(f'PRIMER_INTERNAL_{i}_SEQUENCE')
                                mini_res[f'PRIMER_INTERNAL_0'] = res_dict.get(f'PRIMER_INTERNAL_{i}')
                                mini_res[f'PRIMER_INTERNAL_0_TM'] = res_dict.get(f'PRIMER_INTERNAL_{i}_TM')
                            
                            cand_list = parse_primer3_output(mini_res, config, abs_offset=start)
                            if not cand_list:
                                continue
                            
                            c = cand_list[0]
                            
                            # RAA: Primer3 doesn't pick probes (size limit ~36nt).
                            # find_exo_probe expects the FULL amplicon (including primers).
                            # It uses fwd_len and rev_len to enforce the probe-primer gap.
                            if probe_enabled and not c.get("probe"):
                                try:
                                    fwd = c["forward"]
                                    rev = c["reverse"]
                                    # coordinates are absolute, localize for extraction
                                    rel_fwd_start = fwd.start - start
                                    rel_rev_start = rev.start - start
                                    amp_full = sub_seq[rel_fwd_start : rel_rev_start + rev.length]
                                    
                                    found_probe = find_exo_probe(
                                        amp_full,
                                        fwd_len=fwd.length,
                                        rev_len=rev.length,
                                        config=config,
                                        fwd_start=fwd.start
                                    )
                                    if found_probe:
                                        c["probe"] = found_probe
                                except Exception as e:
                                    logger.debug(f"Probe search failed for pair {i}: {e}")
                                    # Continue without probe — pair is still valid
                            
                            # --- STRICT OVERLAP CHECK ---
                            if c.get("probe"):
                                p = c["probe"]
                                f_end = c["forward"].start + c["forward"].length
                                r_start = c["reverse"].start
                                p_start = p.start
                                p_end = p.start + p.length
                                
                                min_gap = 5
                                if (p_start < f_end + min_gap) or (p_end > r_start - min_gap):
                                    continue  # DISCARD THE ENTIRE CANDIDATE


                            qcr = qc_engine.evaluate_pair_extended(c["forward"], c["reverse"], c.get("probe"))
                            
                            # HARD FILTER CHECK
                            if hard_filter:
                                # Only accept if Tier 1 (0 warnings)
                                if len(qcr.warnings) > 0:
                                    # Still add to excluded to avoid finding it again
                                    f_pos, f_len = res_dict.get(f'PRIMER_LEFT_{i}')
                                    excluded_regions.append([f_pos, f_len])
                                    continue
                            
                            seen_hashes.add(pair_hash)
                            # Store results in a clean structure
                            item = {
                                "triplet": c,
                                "p3_penalty": res_dict.get(f'PRIMER_PAIR_{i}_PENALTY', 99.0),
                                "product_size": res_dict.get(f'PRIMER_PAIR_{i}_PRODUCT_SIZE', 0),
                                "qc": qcr
                            }
                            current_bucket_valid.append(item)
                            
                            if len(current_bucket_valid) >= bucket_quota: break
                        
                        except Exception as e:
                            logger.warning(f"Pair {i} processing failed: {e}")
                            continue

                
                if not hard_filter: break # No looping if hard filter is off
                if len(current_bucket_valid) >= bucket_quota: break
            
            all_valid_candidates.extend(current_bucket_valid)

    logger.info(f"✅ Search complete. Total valid candidates: {len(all_valid_candidates)}")
    
    # 4. Final Ranking Logic (Replace the old Stage 1)
    evaluated_results = []
    for item in all_valid_candidates:
        c = item["triplet"]
        qcr = item["qc"]
        p3_penalty = item["p3_penalty"]
        product_size = item["product_size"]
        
        # Calculate Tier
        num_warnings = len(qcr.warnings)
        tier = 1 if num_warnings == 0 else (2 if num_warnings <= 2 else 3)
        
        # Calculate Amplicon for the result object
        from primerlab.core.models import Amplicon
        fwd = c["forward"]
        rev = c["reverse"]
        amp_seq = sequence[fwd.start : rev.end + 1]
        
        amplicon = Amplicon(
            start=fwd.start, end=rev.end, length=product_size,
            sequence=amp_seq, gc=0.0, tm_forward=fwd.tm, tm_reverse=rev.tm
        )
        
        evaluated_results.append({
            "primers": c, # triplet
            "amplicon": amplicon,
            "qc": qcr,
            "p3_penalty": p3_penalty,
            "tier": tier,
            "score": p3_penalty
        })
    
    # 5. Stage 1: Sort by (tier, p3_penalty) — Clean candidates first, then minor devs, then suboptimal.
    # Within each tier, sort by p3_penalty ascending (lowest is best).
    evaluated_results.sort(key=lambda x: (x["tier"], x["p3_penalty"]))

    # Store Stage 1 Ranks & Initial Scores
    for idx, res in enumerate(evaluated_results):
        res["stage1_rank"] = idx + 1
        res["vienna_penalty"] = 0.0
        res["final_score"] = float(idx + 1)
        res["final_rank"] = idx + 1

    # Log Top 5 for debugging
    for i, res in enumerate(evaluated_results[:5]):
        p_status = "YES" if res["primers"].get("probe") else "NO"
        logger.info(f"Stage 1 Rank {i+1}: Tier {res['tier']} | P3 Penalty={res['p3_penalty']:.2f}, Probe={p_status}")

    # 5.1 Stage 2: ViennaRNA Accessibility Refining (Parallelized)
    vienna_limit = config.get("qc", {}).get("vienna_ranking_limit", 20)
    if vienna_limit > 0 and qc_engine.vienna.is_available:
        count = min(len(evaluated_results), vienna_limit)
        workers = temp_max  # Reuse core count from earlier config
        logger.info(f"Refining Top {count} candidates with ViennaRNA folding at Stage 2 ({workers} workers)...")

        from concurrent.futures import ThreadPoolExecutor, as_completed

        def _fold_one(res):
            """Fold a single amplicon. Returns (res, vienna_result)."""
            amp = res["amplicon"]
            amp_seq = sequence[amp.start : amp.end + 1]
            v_res = qc_engine.evaluate_target_structure(amp_seq)
            return res, amp_seq, v_res

        top_results = evaluated_results[:count]

        with ThreadPoolExecutor(max_workers=workers) as executor:
            futures = {executor.submit(_fold_one, res): res for res in top_results}
            for future in as_completed(futures):
                res, amp_seq, v_res = future.result()

                res["amplicon"].sequence = amp_seq
                res["qc"].additional_metrics = {
                    "vienna_dg": v_res["dg"],
                    "normalized_dg": v_res["normalized_dg"],
                    "energy_parameters": v_res.get("energy_parameters"),
                }

                vienna_penalty = 0.0
                if not v_res["accessible"]:
                    vienna_penalty = abs(v_res["normalized_dg"]) * 1.5
                    res["qc"].warnings.append(
                        f"Amplicon secondary structure stable (normalized ΔG: {v_res['normalized_dg']:.2f} kcal/mol). "
                        f"Target accessibility re-ranking penalty applied: +{vienna_penalty:.2f} ranks."
                    )

                res["vienna_penalty"] = vienna_penalty
                res["final_score"] = float(res["stage1_rank"]) + vienna_penalty

        # Ensure any candidate outside count has high final score
        for res in evaluated_results[count:]:
            res["vienna_penalty"] = 0.0
            res["final_score"] = float(res["stage1_rank"]) + 999.0

        # Re-sort after ViennaRNA penalties
        evaluated_results.sort(key=lambda x: x["final_score"])

        # 5.2 Stage 3: BLAST Off-target Checking (Local or Remote)
        blast_check = config.get("qc", {}).get("blast_offtarget_check", False)
        blast_limit = config.get("qc", {}).get("blast_ranking_limit", 10)
        blast_db = config.get("qc", {}).get("blast_database", "nt")
        blast_mode = config.get("qc", {}).get("blast_mode", "remote")
        local_db_path = config.get("qc", {}).get("blast_local_db_path")
        
        if blast_check and blast_limit > 0:
            count_blast = min(len(evaluated_results), blast_limit)
            from primerlab.core.offtarget.finder import OfftargetHit, OfftargetResult, PrimerPairOfftargetResult
            from primerlab.core.offtarget.scorer import SpecificityScorer
            
            blast_results = {}
            
            if blast_mode == "local":
                db_target = local_db_path or blast_db
                logger.info(f"Stage 3: Running Local BLAST for Top {count_blast} candidates against database '{db_target}'...")
                from primerlab.core.tools.blast_wrapper import BlastWrapper
                blast_wrapper = BlastWrapper()
                
                for res in evaluated_results[:count_blast]:
                    cid = res["stage1_rank"]
                    c = res["primers"]
                    
                    fwd_res = blast_wrapper.run_blastn(c["forward"].sequence, db_target, query_id=f"cand_{cid}_fwd")
                    rev_res = blast_wrapper.run_blastn(c["reverse"].sequence, db_target, query_id=f"cand_{cid}_rev")
                    
                    blast_results[f"cand_{cid}_fwd"] = fwd_res
                    blast_results[f"cand_{cid}_rev"] = rev_res
                    if c.get("probe"):
                        prb_res = blast_wrapper.run_blastn(c["probe"].sequence, db_target, query_id=f"cand_{cid}_prb")
                        blast_results[f"cand_{cid}_prb"] = prb_res
            else:
                logger.info(f"Stage 3: Running Async Remote BLAST for Top {count_blast} candidates against '{blast_db}' database...")
                from primerlab.core.tools.async_blast import AsyncRemoteBlast
                import asyncio
                
                blast_engine = AsyncRemoteBlast(database=blast_db)
                queries = {}
                for res in evaluated_results[:count_blast]:
                    cid = res["stage1_rank"]
                    c = res["primers"]
                    queries[f"cand_{cid}_fwd"] = c["forward"].sequence
                    queries[f"cand_{cid}_rev"] = c["reverse"].sequence
                    if c.get("probe"):
                        queries[f"cand_{cid}_prb"] = c["probe"].sequence
                        
                try:
                    # Handle potential running event loops (like in Jupyter)
                    try:
                        loop = asyncio.get_running_loop()
                    except RuntimeError:
                        loop = None
                        
                    if loop and loop.is_running():
                        import nest_asyncio
                        nest_asyncio.apply()
                        blast_results = loop.run_until_complete(blast_engine.batch_blast(queries))
                    else:
                        blast_results = asyncio.run(blast_engine.batch_blast(queries))
                except Exception as e:
                    logger.error(f"Async BLAST execution failed: {e}")
                    blast_results = {}
            
            if blast_results:
                try:
                    scorer = SpecificityScorer()
                    for res in evaluated_results[:count_blast]:
                        cid = res["stage1_rank"]
                        c = res["primers"]
                        fwd_hits_res = blast_results.get(f"cand_{cid}_fwd")
                        rev_hits_res = blast_results.get(f"cand_{cid}_rev")
                        
                        fwd_offtargets = []
                        if fwd_hits_res and fwd_hits_res.success:
                            fwd_offtargets = [OfftargetHit.from_blast_hit(hit) for hit in fwd_hits_res.hits]
                            
                        rev_offtargets = []
                        if rev_hits_res and rev_hits_res.success:
                            rev_offtargets = [OfftargetHit.from_blast_hit(hit) for hit in rev_hits_res.hits]
                            
                        fwd_result = OfftargetResult(
                            primer_id="forward",
                            primer_seq=c["forward"].sequence,
                            offtarget_count=len(fwd_offtargets),
                            offtargets=fwd_offtargets
                        )
                        
                        rev_result = OfftargetResult(
                            primer_id="reverse",
                            primer_seq=c["reverse"].sequence,
                            offtarget_count=len(rev_offtargets),
                            offtargets=rev_offtargets
                        )
                        
                        # calculate potential products
                        fwd_seqs = {ot.sequence_id for ot in fwd_offtargets}
                        rev_seqs = {ot.sequence_id for ot in rev_offtargets}
                        potential_products = len(fwd_seqs & rev_seqs)
                        
                        pair_result = PrimerPairOfftargetResult(
                            forward_result=fwd_result,
                            reverse_result=rev_result,
                            potential_products=potential_products
                        )
                        
                        fwd_score, rev_score, combined = scorer.score_primer_pair(pair_result)
                        
                        # Store metrics
                        res["specificity_grade"] = combined.grade
                        res["specificity_score"] = combined.overall_score
                        
                        # Apply Penalties
                        if combined.grade in ["D", "F"]:
                            penalty = 50.0
                            res["blast_penalty"] = penalty
                            res["final_score"] += penalty
                            res["qc"].warnings.append(f"CRITICAL: Specificity Grade {combined.grade} (Score: {combined.overall_score}). {potential_products} potential products found!")
                        elif combined.grade == "C":
                            penalty = 10.0
                            res["blast_penalty"] = penalty
                            res["final_score"] += penalty
                            res["qc"].warnings.append(f"WARNING: Specificity Grade C (Score: {combined.overall_score}). High off-target bindings.")
                        else:
                            res["blast_penalty"] = 0.0
                            res["qc"].warnings.append(f"Specificity Grade {combined.grade} (Score: {combined.overall_score}). No significant cross-amplification risks.")
                            
                except Exception as e:
                    logger.error(f"BLAST scoring/processing failed: {e}")
                    
        # Final sort after all stages
        evaluated_results.sort(key=lambda x: x["final_score"])

        # Finalize ranks
        for idx, res in enumerate(evaluated_results):
            res["final_rank"] = idx + 1

        # 5.3 Stage 4: Targeted BLAST Coverage Check (optional verification)
        targeted_check = config.get("qc", {}).get("blast_targeted_check", False)
        targeted_db = config.get("qc", {}).get("blast_targeted_db_path")
        if targeted_check and targeted_db and evaluated_results:
            logger.info(f"Stage 4: Calculating target database coverage using '{targeted_db}'...")
            try:
                # Count total sequences in fasta
                total_seqs = 0
                if os.path.exists(targeted_db):
                    with open(targeted_db, "r") as f:
                        for line in f:
                            if line.startswith(">"):
                                total_seqs += 1
                
                # Check top candidate
                top_res = evaluated_results[0]
                from primerlab.core.tools.blast_wrapper import BlastWrapper
                blast_wrapper = BlastWrapper()
                
                fwd_res = blast_wrapper.run_blastn(top_res["primers"]["forward"].sequence, targeted_db, query_id="fwd_targeted")
                rev_res = blast_wrapper.run_blastn(top_res["primers"]["reverse"].sequence, targeted_db, query_id="rev_targeted")
                
                fwd_hits = fwd_res.hits if fwd_res.success else []
                rev_hits = rev_res.hits if rev_res.success else []
                
                fwd_map = {}
                for h in fwd_hits:
                    fwd_map.setdefault(h.subject_id, []).append(h)
                    
                rev_map = {}
                for h in rev_hits:
                    rev_map.setdefault(h.subject_id, []).append(h)
                    
                covered_subjects = set()
                for sub_id in fwd_map.keys() & rev_map.keys():
                    for f_hit in fwd_map[sub_id]:
                        for r_hit in rev_map[sub_id]:
                            f_start = min(f_hit.subject_start, f_hit.subject_end)
                            r_start = min(r_hit.subject_start, r_hit.subject_end)
                            dist = abs(r_start - f_start)
                            if 100 <= dist <= 1500:
                                covered_subjects.add(sub_id)
                                break
                
                coverage_pct = (len(covered_subjects) / total_seqs * 100) if total_seqs > 0 else 0.0
                logger.info(f"Targeted BLAST Coverage: {len(covered_subjects)} / {total_seqs} sequences covered ({coverage_pct:.2f}%)")
                
                # Store in metrics
                if top_res.get("qc"):
                    top_res["qc"].additional_metrics["targeted_coverage_pct"] = round(coverage_pct, 2)
                    top_res["qc"].additional_metrics["targeted_covered_count"] = len(covered_subjects)
                    top_res["qc"].additional_metrics["targeted_total_count"] = total_seqs
                    top_res["qc"].warnings.append(f"Targeted Database Coverage: {coverage_pct:.1f}% ({len(covered_subjects)}/{total_seqs})")
            except Exception as e:
                logger.error(f"Targeted BLAST coverage check failed: {e}")

    # Translate coordinates back to original sequence space if Smart Slicing was active
    if slice_start > 0:
        logger.info(f"Translating coordinates back to original sequence space (offset: +{slice_start} bp)")
        for res in evaluated_results:
            # Primers (forward, reverse, probe)
            for key in ["forward", "reverse", "probe"]:
                p = res["primers"].get(key)
                if p:
                    p.start += slice_start
                    p.end += slice_start
            # Amplicon
            amp = res.get("amplicon")
            if amp:
                amp.start += slice_start
                amp.end += slice_start

    # 6. Select Top Result and prepare Output
    if evaluated_results:
        top_res = evaluated_results[0]
        primers = top_res["primers"]
        qc_result = top_res["qc"]
        # Only include the TOP amplicon in the main list to avoid confusion
        amplicons = [top_res["amplicon"]]
        logger.info(f"Top candidate selected (Stage 1 Rank: {top_res['stage1_rank']}, Final Rank: {top_res['final_rank']}, Final Score: {top_res['final_score']:.2f})")
    else:
        primers = {}
        qc_result = None
        amplicons = []
        logger.warning("No valid candidates found.")

    # 6.1 Build Ranking Details (for CSV export — all objective physical values)
    ranking_details = []
    # Include up to len(evaluated_results) for better user review
    for res in evaluated_results[:max(20, len(evaluated_results))]:
        row = {
            "rank": res["final_rank"],
            "stage1_rank": res["stage1_rank"],
            "tier": f"Tier {res['tier']}",
            "p3_penalty": round(res["p3_penalty"], 3),
            "vienna_penalty": round(res.get("vienna_penalty", 0.0), 3),
            "final_score": round(res["final_score"], 3),
            "fwd_tm": res["primers"]["forward"].tm if res["primers"].get("forward") else None,
            "rev_tm": res["primers"]["reverse"].tm if res["primers"].get("reverse") else None,
            "prb_tm": res["primers"]["probe"].tm if res["primers"].get("probe") else None,
            "fwd_gc": res["primers"]["forward"].gc if res["primers"].get("forward") else None,
            "rev_gc": res["primers"]["reverse"].gc if res["primers"].get("reverse") else None,
            "product_size": res["amplicon"].length,
            "cross_dimer_dg": res["qc"].cross_dimer_dg,
            "vienna_dg": res["qc"].additional_metrics.get("vienna_dg") if res["qc"] and res["qc"].additional_metrics else None,
            "normalized_dg": res["qc"].additional_metrics.get("normalized_dg") if res["qc"] and res["qc"].additional_metrics else None,
            "qc_warnings": len(res["qc"].warnings),
            "fwd_seq": res["primers"]["forward"].sequence if res["primers"].get("forward") else None,
            "rev_seq": res["primers"]["reverse"].sequence if res["primers"].get("reverse") else None,
            "prb_seq": res["primers"]["probe"].sequence if res["primers"].get("probe") else None,
        }
        ranking_details.append(row)

    # 6.2 Prepare Detailed Alternatives (Full JSON Data)
    num_alt_export = config.get("output", {}).get("num_results_to_export", 10)
    alternatives_data = []
    for res in evaluated_results[:num_alt_export]:
        alt = {
            "final_rank": res["final_rank"],
            "stage1_rank": res["stage1_rank"],
            "tier": res["tier"],
            "p3_penalty": round(res["p3_penalty"], 3),
            "vienna_penalty": round(res.get("vienna_penalty", 0.0), 3),
            "final_score": round(res["final_score"], 3),
            # The candidate dict carries `probe_annotation`, a plain dict, alongside
            # the Primer objects. Calling .to_dict() on it raises AttributeError and
            # takes down the whole run, so pass through anything already serialisable.
            "primers": {k: (v.to_dict() if hasattr(v, "to_dict") else v)
                        for k, v in res["primers"].items() if v is not None},
            "amplicon": res["amplicon"].to_dict(),
            "qc": res["qc"].to_dict(),
            "visual_map": create_amplicon_map(
                res["amplicon"].sequence,
                res["primers"].get("forward"),
                res["primers"].get("reverse"),
                res["primers"].get("probe"),
                amp_start=res["amplicon"].start
            )
        }
        alternatives_data.append(alt)

    # 6. Final Result Object
    if evaluated_results:
        top_res = evaluated_results[0]
        primers = top_res["primers"]
        amplicons = [top_res["amplicon"]]
        qc_result = top_res["qc"]
    else:
        top_res = {}
        primers = {}
        amplicons = []
        qc_result = None

    # 7. Metadata & Result
    from primerlab import __version__
    metadata = RunMetadata(
        workflow="raa",
        timestamp=datetime.now(timezone.utc).isoformat(),
        version=__version__,
        parameters=config.get("parameters", {})
    )

    # Add map to top candidate metadata if candidates exist
    if amplicons:
        metadata.parameters["visual_map"] = create_amplicon_map(
            amplicons[0].sequence,
            primers.get("forward"),
            primers.get("reverse"),
            primers.get("probe"),
            amp_start=amplicons[0].start
        )

    result = WorkflowResult(
        workflow="raa",
        primers=primers,
        amplicons=amplicons,
        metadata=metadata,
        qc=qc_result,
        score=top_res.get("score") if evaluated_results else None,
        visual_map=metadata.parameters.get("visual_map"),
        alternatives=alternatives_data,
        ranking_details=ranking_details,
        raw={}
    )

    # Auto-validate if enabled
    advanced = config.get("advanced", {})
    if advanced.get("auto_validate", False) and primers:
        try:
            from primerlab.core.insilico import run_insilico_pcr

            fwd_primer = primers.get("forward")
            rev_primer = primers.get("reverse")

            if fwd_primer and rev_primer:
                thermo_params = config.get("parameters", {}).get("thermodynamics", {})
                raa_params = {
                    "annealing_temp": advanced.get("reaction_temperature", 39.0),
                    "mg_conc": thermo_params.get("salt_divalent", 14.0),
                    "na_conc": thermo_params.get("salt_monovalent", 50.0),
                    "dntp_conc": thermo_params.get("dntp_conc", 0.8),
                    "product_size_min": 50,
                    "product_size_max": 1000
                }
                validation_result = run_insilico_pcr(
                    template=sequence,
                    forward_primer=fwd_primer.sequence,
                    reverse_primer=rev_primer.sequence,
                    template_name="raa_auto_validation",
                    params=raa_params
                )

                # Add validation summary to result
                result.insilico_validation = {
                    "success": validation_result.success,
                    "products_count": len(validation_result.products),
                    "warnings": validation_result.warnings
                }

                # Probe binding check
                probe = primers.get("probe")
                if probe and validation_result.products:
                    from primerlab.api import simulate_probe_binding_api
                    prod = validation_result.products[0]
                    try:
                        probe_bind = simulate_probe_binding_api(
                            probe_sequence=probe.sequence,
                            amplicon_sequence=prod.product_sequence,
                            min_temp=30.0,
                            max_temp=75.0,
                            na_concentration=raa_params["na_conc"]
                        )
                        result.insilico_validation["probe_binding"] = {
                            "tm": probe_bind.get("tm"),
                            "grade": probe_bind.get("grade"),
                            "quality_score": probe_bind.get("quality_score"),
                            "position": probe_bind.get("position"),
                            "warnings": probe_bind.get("warnings")
                        }
                    except Exception as pe:
                        logger.warning(f"Probe binding simulation failed: {pe}")

                logger.info(f"Auto-validation: {'PASS' if validation_result.success else 'FAIL'} - {len(validation_result.products)} product(s)")
        except Exception as e:
            logger.warning(f"Auto-validation failed: {e}")

    return result
