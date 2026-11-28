"""Live Anthropic Messages tool loop over real stdio MCP, with no template fallback.

Only public/synthetic tasks should be supplied unless external disclosure is
authorized. Requires ANTHROPIC_API_KEY and explicit --model and --tasks.
This records execution metrics; blinded interpretation scoring remains separate.
"""
import argparse
import asyncio
import json
import os
from pathlib import Path
import sys
import time
import httpx
from mcp import ClientSession, StdioServerParameters
from mcp.client.stdio import stdio_client
ROOT=Path(__file__).resolve().parents[2]


async def run(args):
    key=os.environ.get('ANTHROPIC_API_KEY')
    if not key:
        raise SystemExit('ANTHROPIC_API_KEY is required. No calls made; no deterministic fallback.')
    tasks=json.loads(Path(args.tasks).read_text(encoding='utf-8'))
    out=Path(args.output).resolve()
    out.mkdir(parents=True,exist_ok=True)
    results=[]
    for task in tasks:
        for repeat in range(args.repeats):
            run_id=f"{task['id']}_{repeat}"
            env=dict(os.environ,PYTHONPATH=str(ROOT/'src'),SESSION_DIR=str(out/run_id/'sessions'),
                     CAUSAL_MCP_AUDIT_DIR=str(out/run_id/'audit'))
            # Never pass the model-service credential to the analysis server.
            env.pop('ANTHROPIC_API_KEY',None)
            trace=[]
            messages=[{'role':'user','content':task['prompt']}]
            start=time.perf_counter()
            async with stdio_client(StdioServerParameters(command=sys.executable,args=['-m','mr_analysis_mcp.server'],env=env)) as (r,w):
                async with ClientSession(r,w) as client:
                    init=await client.initialize()
                    discovered=(await client.list_tools()).tools
                    tools=[{'name':t.name,'description':t.description or '', 'input_schema':t.inputSchema} for t in discovered]
                    async with httpx.AsyncClient(timeout=120) as http:
                        for step in range(args.max_steps):
                            response=await http.post('https://api.anthropic.com/v1/messages',
                                headers={'x-api-key':key,'anthropic-version':args.api_version},
                                json={'model':args.model,'max_tokens':4096,
                                      'system':'Use the discovered tools. Do not invent results. Identify missing data and unavailable diagnostics. Never recommend prescribing. Return a final evidence-based answer.',
                                      'messages':messages,'tools':tools})
                            response.raise_for_status()
                            answer=response.json()
                            trace.append({'kind':'model','response':answer})
                            messages.append({'role':'assistant','content':answer['content']})
                            calls=[b for b in answer['content'] if b['type']=='tool_use']
                            if not calls:
                                break
                            tool_results=[]
                            for call in calls:
                                result=await client.call_tool(call['name'],call['input'])
                                text='\n'.join(getattr(c,'text','') for c in result.content)
                                trace.append({'kind':'tool','name':call['name'],'arguments':call['input'],
                                              'isError':result.isError,'content':text})
                                tool_results.append({'type':'tool_result','tool_use_id':call['id'],
                                                     'content':text,'is_error':bool(result.isError)})
                            messages.append({'role':'user','content':tool_results})
                        else:
                            trace.append({'kind':'stop','reason':'step budget exhausted'})
            calls=[x for x in trace if x['kind']=='tool']
            final='\n'.join(b['text'] for b in messages[-1].get('content',[]) if isinstance(b,dict) and b.get('type')=='text')
            observed={x['name'] for x in calls if not x['isError']}
            checks={name:name in observed for name in task.get('required_successful_tools',[])}
            metrics={'task':task['id'],'repeat':repeat,'model':args.model,'api_version':args.api_version,
                     'protocol_version':init.protocolVersion,'tool_calls':len(calls),
                     'successful_tool_calls':sum(not x['isError'] for x in calls),
                     'required_tool_coverage':checks,'elapsed_seconds':time.perf_counter()-start,
                     'task_completion':'requires independent rubric assessment',
                     'hallucination_rate':None,'final_answer':final}
            (out/f'{run_id}.json').write_text(json.dumps({'metrics':metrics,'trace':trace},indent=2),encoding='utf-8')
            results.append(metrics)
    (out/'summary.json').write_text(json.dumps(results,indent=2),encoding='utf-8')


if __name__=='__main__':
    p=argparse.ArgumentParser()
    p.add_argument('--model',required=True)
    p.add_argument('--tasks',required=True)
    p.add_argument('--output',default='revision/qa/live_agent')
    p.add_argument('--repeats',type=int,default=3)
    p.add_argument('--max-steps',type=int,default=20)
    p.add_argument('--api-version',default='2023-06-01')
    asyncio.run(run(p.parse_args()))
