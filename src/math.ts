export type Matrix = number[][];
export type EigenPair = { value:number; vector:number[]; residual:number };
export function identity(n:number):Matrix{return Array.from({length:n},(_,i)=>Array.from({length:n},(_,j)=>i===j?1:0));}
export function multiply(A:Matrix,B:Matrix):Matrix{return A.map(row=>B[0].map((_,j)=>row.reduce((s,x,k)=>s+x*B[k][j],0)));}
export function norm(v:number[]):number{return Math.sqrt(v.reduce((s,x)=>s+x*x,0));}
export function solveSymmetric(input:Matrix,tol=1e-11,maxIter=10000):EigenPair[]{
 const n=input.length; if(n<2||n>8||input.some(r=>r.length!==n))throw new Error("Enter a square matrix from 2×2 to 8×8.");
 if(input.some(r=>r.some(x=>!Number.isFinite(x))))throw new Error("Every matrix entry must be a finite number.");
 for(let i=0;i<n;i++)for(let j=i+1;j<n;j++)if(Math.abs(input[i][j]-input[j][i])>1e-9)throw new Error("This solver currently requires a real symmetric matrix (aᵢⱼ = aⱼᵢ).");
 const A=input.map(r=>[...r]), V=identity(n);
 for(let iter=0;iter<maxIter;iter++){
  let p=0,q=1,max=0;
  for(let i=0;i<n;i++)for(let j=i+1;j<n;j++)if(Math.abs(A[i][j])>max){max=Math.abs(A[i][j]);p=i;q=j;}
  if(max<tol)break;
  const theta=0.5*Math.atan2(2*A[p][q],A[q][q]-A[p][p]), c=Math.cos(theta),s=Math.sin(theta);
  const app=A[p][p],aqq=A[q][q],apq=A[p][q];
  A[p][p]=c*c*app-2*s*c*apq+s*s*aqq; A[q][q]=s*s*app+2*s*c*apq+c*c*aqq; A[p][q]=A[q][p]=0;
  for(let k=0;k<n;k++)if(k!==p&&k!==q){const akp=A[k][p],akq=A[k][q];A[k][p]=A[p][k]=c*akp-s*akq;A[k][q]=A[q][k]=s*akp+c*akq;}
  for(let k=0;k<n;k++){const vkp=V[k][p],vkq=V[k][q];V[k][p]=c*vkp-s*vkq;V[k][q]=s*vkp+c*vkq;}
 }
 return Array.from({length:n},(_,i)=>{let vec=V.map(r=>r[i]);const m=norm(vec);vec=vec.map(x=>x/m);const Av=input.map(row=>row.reduce((s,x,j)=>s+x*vec[j],0));const residual=norm(Av.map((x,j)=>x-A[i][i]*vec[j]));return {value:A[i][i],vector:vec,residual};}).sort((a,b)=>b.value-a.value);
}
export function matVec(A:Matrix,v:number[]){return A.map(r=>r.reduce((s,x,j)=>s+x*v[j],0));}
export function format(x:number,d=5){return Number(x.toFixed(d)).toString();}
export function matrixLatex(A:Matrix){return A.map(r=>r.map(x=>format(x,3)).join(" & ")).join(" \\\\ ");}
