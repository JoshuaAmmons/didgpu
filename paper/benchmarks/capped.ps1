# capped.ps1 <GB> <bash script> [args]: run a script and everything it starts inside a Windows job
# object. The job as a whole can never commit more than <GB>; allocations past that fail in the
# R process that asked. All of it dies if this process does, and runs at below-normal priority.
param([int]$GB,[string]$Script,[Parameter(ValueFromRemainingArguments=$true)]$Rest)
Add-Type -TypeDefinition @'
using System; using System.Runtime.InteropServices;
public static class Job {
 [StructLayout(LayoutKind.Sequential)] struct Basic { public long a,b; public uint Flags; public UIntPtr c,d; public uint e; public UIntPtr f; public uint Priority,g; }
 [StructLayout(LayoutKind.Sequential)] struct Io { public ulong a,b,c,d,e,f; }
 [StructLayout(LayoutKind.Sequential)] struct Ext { public Basic B; public Io I; public UIntPtr Proc, JobMem, p, q; }
 [DllImport("kernel32.dll")] static extern IntPtr CreateJobObject(IntPtr a, string n);
 [DllImport("kernel32.dll",SetLastError=true)] static extern bool SetInformationJobObject(IntPtr j,int c,ref Ext i,int l);
 [DllImport("kernel32.dll",SetLastError=true)] static extern bool AssignProcessToJobObject(IntPtr j, IntPtr p);
 [DllImport("kernel32.dll")] static extern IntPtr GetCurrentProcess();
 public static bool Cap(long bytes) { var e=new Ext(); e.B.Flags=0x200|0x2000|0x20; e.B.Priority=0x4000; e.JobMem=(UIntPtr)(ulong)bytes; var j=CreateJobObject(IntPtr.Zero,null); return SetInformationJobObject(j,9,ref e,Marshal.SizeOf(e)) && AssignProcessToJobObject(j,GetCurrentProcess()); }
}
'@
if (-not [Job]::Cap([long]$GB*1GB)) { Write-Output "could not set the cap - not running"; exit 9 }
& 'C:\Program Files\Git\bin\bash.exe' $Script @Rest
exit $LASTEXITCODE
